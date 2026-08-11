# `starfish relocate` — presence/PRESENCE boundary detection

**Design + implementation notes, 2026-08-11.** Fork of `egluckthaler/starfish` (AGPL-3.0). Written
to be **merged upstream**, not to live as a permanent fork — Emile is a co-author on the paper and
the author of starfish, so the target is a module that reads like the rest of the toolkit.

Status: **implemented and running end to end.** Validation not yet done — see *Gating tests*.

## The gap this fills

`starfish insert` finds element boundaries by **presence/ABSENCE**: it searches for a related genome
that LACKS the element, so the element's two flanks abut. That works, and it is the evidence class
behind `dr_positive` (1,063 rows, all `boundary=empty`).

It cannot be used where no empty site exists or can be recognised. Measured on our corpus: of 810
elements whose boundary was supported only by flank variation, **657 (81%) were never scorable by the
empty-site route** — no genome in the source's genus had both flanks land on a single contig, so the
presence/absence test could not be *attempted*, let alone fail. By contrast **47 of 47** elements
found by both methods were scorable. Presence/absence needs surviving synteny; where rearrangement,
distance or assembly fragmentation has removed it, the test is impossible rather than negative.

(That 81% is a **floor**. Scorability is computed from flank windows that contain element sequence,
and contamination can only ADD BLAST hits, never remove the host-driven ones — so it can only make an
element look *more* scorable than it is. The `-max_target_seqs 5000` cap that could have broken that
monotonicity does not bind: the busiest query in the corpus reaches 154 distinct targets, 32× below
the cap.)

`relocate` detects the boundary by **presence/PRESENCE**: the same element at two loci, where the
sequence *beyond* the element differs. It needs no empty site and no surviving synteny with an
element-free genome.

## Input parity with `insert` — the constraint that shaped the design

The first draft of this document had `relocate` taking `-e`, a BED of KNOWN element boundaries. That
was wrong, and wrong in a way that would have quietly limited the module to refining answers we
already had. **`insert` is given candidate CAPTAINS (`-b` + `-i`) and discovers the boundary.**
`relocate` takes exactly the same required arguments, so any dataset already prepared for `insert`
runs through `relocate` unchanged:

    -a assembly tsv    -d blast db    -b captain bed    -i idtag    -x prefix    -o outdir

You do not know where the element is. That is the measurement, not an input.

## The method

    1. TILE      the region around each captain into fixed --chunk windows, running outward to
                 --length max in BOTH directions, clipped at contig ends. The captain itself is
                 chunk C0.
    2. SEARCH    blastn every chunk against the database, in ONE batched search rather than one
                 search per element.
    3. WALK      for each target genome, walk the chunk series outward from the captain while
                 consecutive chunks stay CO-LINEAR: same target contig, consistent order, one
                 orientation, target gaps under --maxjump.
    4. BREAK     where the co-linear run stops is the breakpoint — and it is a breakpoint in both
                 genomes at once, in real coordinates.
    5. CALL      does co-linearity resume BEYOND the break? If yes the two genomes share the flank
                 too and this is one locus seen twice. If no, the flanks diverge: a relocation, and
                 both boundaries are supported.

The captain is the **anchor**: a target genome where the captain does not align carries no comparable
copy, which is the presence/ABSENCE case `insert` handles — a precondition, not a failure.

### Why the ordering matters — the mistake this design exists to avoid

Our first implementation did the reverse: it cut fixed 20 kb flank windows **from a predicted
boundary**, sketched them with k-mers, and compared element A to element B window-by-window at
matching indices. Three consequences, all avoided above:

1. **It assumed the boundary.** The predicted edge sat 4.7 kb (captain-side) / 7.2 kb (far-side)
   INSIDE the true element, so each "flank" window contained element sequence. Measured consequence:
   across 15,246 element pairs, two elements with different cargo got a different "flank" 97.3% of
   the time (OR = 147) — the flank was reporting cargo.
2. **Index-matched comparison assumed the two boundaries were IN REGISTER.** If one element's edge is
   short by 5 kb, its window *k* is compared against a window 5 kb offset in the other, and
   everything mismatches — a false relocation call caused by boundary error alone, at an unmeasured
   rate in both directions.
3. **It could not emit a boundary at all.** k-mer containment carries no coordinates.

Anchoring on the captain and taking the synteny breakpoint removes all three: the boundary is an
output rather than an input, each copy's breakpoint is found from its own alignments, and
registration is irrelevant because nothing is compared by index.

## Five outcomes, none of which may be collapsed

| call | meaning |
|---|---|
| `DIFFERENT_SITE` | synteny breaks on both sides and the flanks diverge — a relocation; boundary emitted |
| `SAME_SITE` | co-linearity resumes past the break — one locus seen twice, not two loci |
| `CO_LINEAR` | the run reached `--length` max without breaking — the two genomes are simply syntenic here. A real negative |
| `CAPTAIN_ONLY` | the block breaks, but is shorter than `--length` min — the CAPTAIN GENE in a new context, which is a fact about the gene, not an element boundary |
| `UNSCORABLE` | a contig ended first — no data, and **not** a negative |

`CAPTAIN_ONLY` is the one that changes numbers. On the first 5-captain test, **six of eight**
apparent `DIFFERENT_SITE` calls had shared blocks of 6.8–11.8 kb: the tyrosine recombinase turning up
in a different genomic context with no element-sized block around it. Counting those as relocations
overstated the yield threefold. Roughly half of all captain-bearing loci carry nothing but the
captain, so this population is large and has to be named rather than absorbed.

## Interface

    starfish relocate -a assembly.tsv -d blastdb -b captains.bed -i tyr -x prefix -o outdir

    --chunk       INT   bp per query chunk tiled outward from the captain      (default: 5000)
    --length      I-I   min-max element length; bounds the tiling radius       (default: 15000-800000)
    --pid         INT   min perc identity                                      (default: 90)
    --hsp         INT   min alignment length, bp                               (default: 1000)
    --maxjump     INT   max target gap between consecutive co-linear chunks    (default: 3 x --chunk)
    --minanchor   INT   min co-linear chunks incl. the captain                 (default: 2)
    --minflank    INT   bp of co-linear sequence beyond a break to call
                        SAME_SITE rather than DIFFERENT_SITE                   (default: 10000)
    --blastopts   STR   options passed to blastn

`--blastopts` dominates runtime: `insert`'s default is
`-task dc-megablast -evalue 0.0001 -max_target_seqs 1000000`, and on a 17-genome / 547 MB test that
single blastn took 19.5 of a 22.7 minute run. `dc-megablast` buys sensitivity below ~90% identity,
which cross-genus flank matching needs; keep it as the default and let users trade it.

## Cost, and how this scales

Tiling to `--length` max in both directions is the cost driver: 221 captains at a 200 kb radius
produce 13,210 chunks / 65 MB of query. Two things make the full corpus tractable, neither yet
implemented:

1. **Run per genus, as `insert` and the empty-site search already do.** `--pid 90` cannot be met
   across genera, so cross-genus comparisons are wasted work. ~290 genus jobs is also exactly the
   many-small-jobs shape that suits HTCondor.
2. **Adaptive tiling.** Start at a modest radius and re-tile outward only for captains whose walk
   returns `CO_LINEAR` (i.e. actually reached the limit). Most elements are far below 800 kb, so the
   large radius is paid for on every captain to serve a small minority.

## Output

`<prefix>.relocate.bed` — the standard 7-column starfish BED, one consensus boundary per captain,
taken as the modal breakpoint across all targets supporting a `DIFFERENT_SITE` call, with
`SUPPORT=n`. Consensus across independent copies is the point: a boundary seen once is an alignment,
a boundary seen in three unrelated genomes is a property of the element.

`<prefix>.relocate.stats` — one row per (captain, target genome), carrying both breakpoints, the
co-linear run lengths, the beyond-break co-linearity on each side, the per-side call, `siteCall` and
`elementCall`.

## Gating tests — none of these has been run

1. **Signed agreement with the existing calls.** `proto/compare_to_manifest.py`. Note the sign: the
   k-mer route's edges are known to sit ~4.7 kb / ~7.2 kb inside the true element, so the manifest is
   a systematically SHORT reference, not a correct one. Agreement to the base pair would be the *bad*
   outcome — it would mean relocate inherited the same error. The prediction is a median offset near
   **+11.9 kb total**, recovered independently by a method sharing none of the k-mer machinery.
2. **Held-out empty sites.** Take elements that DO have an empty site, hide it, call the boundary by
   `relocate` alone, compare base-pair. This is the paper's validation figure — the right test,
   because presence/presence is supposed to reach elements presence/absence cannot. Needs a genus
   with many empty-site calls; Talaromyces has only 4, so this runs on Aspergillus (683) or
   Fusarium (365).
3. **Head-to-head against the k-mer route.** How many existing relocation calls were registration
   artifacts (defect 2)? Until this exists, every count from the k-mer route is provisional.

## Upstream path

`Parse_longest_HSP_per_genome`, `Parse_longest_HSP_per_query`, `Print_bed`, `Print_stats` and
`Opts_check` currently live inside `main/insert`. Lifting them into `Fishtank::Utils` is a clean
behaviour-preserving PR that should land FIRST, so the `relocate` diff is small and reviewable.
`relocate` presently carries its own `Print_bed`/`Print_stats`/`Opts_check`, which is the duplication
that refactor removes.
