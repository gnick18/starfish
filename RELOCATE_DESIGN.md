# `starfish relocate` — presence/PRESENCE boundary detection

**Implementation notes, 2026-08-12.** Fork of `egluckthaler/starfish` (AGPL-3.0), written to be
**merged upstream** rather than live as a permanent fork — Emile is the author of starfish and a
co-author on the paper, so the target is a module that reads like the rest of the toolkit.

**Status: implemented, 9/9 on synthetic ground truth, partially validated on real data.** What is
and is not established is set out at the bottom; read that before quoting anything from here.

## The gap this fills

`starfish insert` finds boundaries by **presence/ABSENCE**: it locates a related genome that LACKS
the element, so the element's two flanks abut. That is the evidence behind `dr_positive`.

It cannot run where no empty site is recognisable. Measured on our corpus, of 810 elements whose
boundary was supported only by flank variation, **657 (81%) were never scorable by the empty-site
route** — no genome in the source's genus had both flanks on a single contig, so the test could not
be *attempted*. By contrast 47 of 47 elements found by both methods were scorable.

`relocate` detects the boundary by **presence/PRESENCE**: the same element at two loci, where the
sequence *beyond* it differs. It needs no empty site.

## Input parity with `insert`

`insert` is given candidate CAPTAINS, not boundaries, and discovers the edge. `relocate` takes the
same required arguments, so any dataset prepared for `insert` runs through it unchanged:

    -a assembly tsv   -d blast db   -b captain bed   -i idtag   -x prefix   -o outdir

An earlier draft took `-e known boundaries`, which would have made this a refiner of answers we
already had rather than a detector. The boundary is the measurement, never an input.

## The method

    1. TILE     the region around each captain into --chunk windows, outward to --length max.
                The captain itself is chunk C0 and is the anchor.
    2. SEARCH   one batched blastn of every chunk (not one search per element).
    3. WALK     per target genome, step outward while chunks stay CO-LINEAR: same contig,
                consistent order, one orientation, target gaps under --maxjump, tolerating up to
                --maxgapchunks missing chunks.
    4. BREAK    where the co-linear run stops is the candidate boundary, in both genomes at once.
    5. CLASSIFY compare the sequence BEYOND the break directly. Homologous -> same locus.
                No homology -> a jump, and the break is a real edge.
    6. VERIFY   re-align the called region with nucmer; the target must cover --minintcov of it.

## Outcomes — none of which may be collapsed

| call | meaning |
|---|---|
| `DIFFERENT_SITE` | flanks differ on both sides — a relocation; **the only class with a callable edge** |
| `DIFFERENT_SITE_WEAK` | one side rests on absence of flank homology rather than on positive difference |
| `SAME_SITE` | flanks agree — element confirmed present, **NO boundary information** |
| `CO_LINEAR` | the run reached `--length` max without breaking — the genomes are simply syntenic |
| `CAPTAIN_ONLY` | the shared block is below `--length` min — the captain gene in a new context |
| `PARTIAL_COPY` | the target carries less than `--minintcov` of the element — a fragment, not a copy |
| `UNSCORABLE` | no comparison was possible — **absent evidence, not a negative** |

`SAME_SITE` is the one most easily misread. presence/presence locates an edge by finding where two
copies STOP sharing sequence, so it needs the flanks to differ. Where they agree there is no
transition to find: the element is confirmed present and its edges cannot be called at all. It
belongs with untested captains for boundary purposes.

## What each parameter is actually for

| flag | default | why |
|---|---|---|
| `--pid` | 90 | **how similar two copies must be to count as the same element.** ~95+ within a population, 90 within a species, 75–85 across species/genera. Below 90 the search task switches to dc-megablast automatically |
| `--blastopts` | `-task dc-megablast` | matches `insert`. megablast is ~7× faster and adequate WITHIN a species, but cannot seed on diverged copies and would report fewer relocations than `insert` finds on the same input |
| `--hsp` | 1000 | do NOT lower to chase sensitivity — 500 and 300 both *reduce* recovery, because permissive HSPs manufacture spurious flank homology |
| `--maxjump` | 6 × chunk | real elements carry internal structural variation >15 kb. Raising 3×→6× took distal error 19,074 → 7,224 bp and SATURATES there |
| `--maxgapchunks` | 6 | crosses 30 kb of internal difference. **Set from synthetic, not real data** — a larger cargo block will still stop the walk |
| `--flankpid` | 70 | deliberately BELOW `--pid`: the question is whether ANY homology survives, not whether it is fresh. Forced below `--pid` if set higher |
| `--minintcov` | 0.5 | fraction of the called element the target must carry, via nucmer. Mirrors `insert`'s `Insert_alignment_check`, inverted — insert CAPS coverage in an empty site, relocate FLOORS it in a copy |
| `--startradius` | 50000 | adaptive tiling: 83% of walks resolve within 50 kb at 6.5% of the query volume. **Verified to give identical calls to exhaustive tiling** |
| `--maxhopplaces` / `--minhopconfirm` | 3 / 1 | guards on the contig hop, below |

## Contig hops — walking an element across an assembly join

Assembly joins are artifacts of sequencing, not element boundaries, so a walk locked to one target
contig reports edges that do not exist. Observed directly: a walk stopped at chunk 13 while chunks
13–17 marched consecutively along a *different contig of the same genome* — 55 kb of element,
present in the very target being compared, unreachable.

Hops are guarded, because assemblies break **at repeats**, so a hop is attempted exactly where
sequence is least unique:

1. the current contig must have **run out** — a hop is licensed by missing sequence, never by
   missing homology
2. the landing must sit at the **new contig's own edge**, so the contigs abut at the join
3. the landing chunk must not be promiscuous (`--maxhopplaces`)
4. following chunks must continue **co-linearly and in one orientation** — a chimeric contig will
   not march along a diagonal
5. **rejected outright** if more than one contig qualifies: a real join has one, several is what a
   repeat looks like

Not implemented: full reciprocity — walking back from the new contig to confirm it returns.

## Absent evidence is reported, not inferred

Every count has a denominator, and it is not the number of captains — it is the number of
comparisons that could be made. `<prefix>.relocate.absent` names each unpowered captain and why,
with reasons kept apart because they have different remedies:

    no target carried a comparable copy    -> a sampling fact; more genomes
    ran off the target contig              -> a sequence-quality fact; better assemblies
    source sequence is a run of Ns         -> missing data
    element continues on another contig    -> a hop was not licensed
    target assembly too fragmented         -> ineligible input, known before the run

An up-front contiguity check names ineligible genomes **before** the run: a contig shorter than
element + flank cannot support the test at all. Measured, fusxyl (N50 0.05 Mb) produced 63 of 74
comparisons UNSCORABLE, against aspory (N50 4.89 Mb) which produced boundaries.

## Established, and not

**Established.**
- 9/9 on synthetic genomes with known boundaries, including three where the target's copy is split
  across contigs. Both jump edges accurate to **1 bp**.
- Adaptive tiling gives **identical calls** to exhaustive tiling (0 decision-column differences).
- The flank homology test removes **48% of jump calls** as false positives, one-directional, with
  the threshold in an empirical gap (jumps ≤925 bp of flank homology, same-site ≥1,728 bp).
- Distal-edge accuracy on 24 contiguous genomes: **median +60 bp, ~half within 5 kb, n≈43**,
  consistent across adaptive, exhaustive and hop-enabled runs.

**Not established.**
- Recovery is ~30–55% of evaluated elements and the causes are only partly separated.
- Contig hops fire on real data (45 of 619 comparisons) but have **not** been shown to improve
  accuracy; on contiguous genomes most hopped comparisons still end UNSCORABLE.
- `--maxgapchunks` is the one default taken from synthetic rather than real data.
- No head-to-head runtime or recall comparison against `insert` on the same task.

## Upstream path

`Parse_longest_HSP_per_genome`, `Print_bed`, `Print_stats` and `Opts_check` live inside
`main/insert`. Lifting them into `Fishtank::Utils` is a behaviour-preserving PR that should land
first, so the `relocate` diff is small and reviewable.
