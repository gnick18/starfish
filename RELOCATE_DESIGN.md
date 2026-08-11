# `starfish relocate` — presence/PRESENCE boundary detection

**Draft design, 2026-08-11.** Fork of `egluckthaler/starfish` (AGPL-3.0). Written to be **merged
upstream**, not to live as a permanent fork — Emile is a co-author on the paper and the author of
starfish, so the target is a module that reads like the rest of the toolkit.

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

`relocate` detects the boundary by **presence/PRESENCE**: the same element at two loci, where the
sequence *beyond* the element differs. It needs no empty site and no synteny.

## The method

    1. QUERY    the element INTERIOR sequence. Not a flank -- the interior is the part we are most
               confident about, anchored by the captain and bounded by --length.
    2. SEARCH   blastn the interior against the assembly database. Hits are COPIES of the element.
    3. BOUNDARY the ALIGNMENT ENDPOINTS. Where element sequence stops matching IS the edge, in real
               coordinates, discovered separately for every copy.
    4. FLANKS   extracted AFTER the boundary is known, from each copy's own endpoints, so they are
               guaranteed to be host sequence rather than element.
    5. CALL     compare beyond-sequence between copies. Different on both sides = a different
               insertion site, and both boundaries are then supported.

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
   everything mismatches — a false relocation call caused by boundary error alone. The error rate in
   both directions is unmeasured.
3. **It could not emit a boundary at all.** k-mer containment carries no coordinates.

Anchoring on the interior and taking the alignment endpoint removes all three: the boundary is an
output rather than an input, and each copy's flank is defined from its own endpoint, so registration
is irrelevant.

## Interface — mirrors `insert` so the two are interchangeable

    starfish relocate [args]

    Required:
      -a, --assembly    FILE   2 column tsv: genomeID, path to assembly FASTA
      -d, --database    PATH   BLAST database containing all assemblies in --assembly
      -e, --elements    FILE   BED of KNOWN element boundaries (output by `insert` or `summarize`)
      -x, --prefix      STR    prefix for naming output files
      -o, --outdir      DIR    output directory

    Required, with defaults:
      -s, --separator   STR    genomeID/featureID separator            (default: '_')
      -T, --threads     INT    threads for parallel BLASTn             (default: 2)
      --pid             INT    min perc identity                       (default: 90)
      --hsp             INT    min alignment length, bp                (default: 1000)
      --length          I-I    min-max element length                  (default: 15000-800000)
      --flank           INT    bp of beyond-sequence to compare        (default: 10000)
      --maxflanksim     FLT    max beyond-sequence identity to call a
                               site DIFFERENT                          (default: 0.10)
      --minintcov       FLT    min interior coverage to call a hit a
                               COPY of the element                     (default: 0.75)
      --blastopts       STR    options passed to blastn

`--blastopts` matters for cost: `insert`'s default is
`-task dc-megablast -evalue 0.0001 -max_target_seqs 1000000`, and on a 17-genome / 547 MB test that
single blastn took **19.5 of a 22.7 minute run**. `dc-megablast` buys sensitivity below ~90% identity,
which is needed when searching across a genus; keep it as the default and let users trade it.

## Reuse — what already exists in the toolkit

From `lib/Fishtank/Utils.pm`, all already exported:

| function | use |
|---|---|
| `Glofish_bed_hash` | parse the 7-column BED (`contigID begin end featureID idtag strand regionID`) |
| `Fasta_hash_many_files` | load assemblies from the `--assembly` tsv |
| `Sort_bed_hash_by_coordinate` | order regions |
| `Reverse_complement` | strand handling |
| `Open_FH`, `Commandline_check`, `Format_check_fasta_paths` | boilerplate, dependency and input checks |
| `Parse_region_boundaries`, `Parse_known_elements` | existing boundary parsing |

From `main/insert`, worth **refactoring into `Utils.pm`** rather than copying, so both modules share
one implementation: `Parse_longest_HSP_per_genome` (1685), `Parse_longest_HSP_per_query` (1606),
`Print_bed` (366), `Print_stats` (314), `Opts_check` (1845). Lifting these is a clean, reviewable
first PR that changes no behaviour and makes `relocate` a much smaller diff.

## Output — mirrors `insert`'s shapes

`<prefix>.relocate.bed` — same 7-column contract as every other starfish BED.

`<prefix>.relocate.stats` — one row per (element, copy):

    elementID  elementCaptainID  elementContigID  elementBegin  elementEnd  elementLength  elementStrand
    copyGenomeID  copyContigID  copyBegin  copyEnd  copyLength  copyStrand
    interiorCoverage  upFlankIdentity  downFlankIdentity  siteCall  quality  warnings

`siteCall ∈ {DIFFERENT_SITE, SAME_SITE, UNSCORABLE}`. `UNSCORABLE` is a real third outcome — a copy at
a contig edge has no beyond-sequence on one side, and that is not the same as "same site". Do not
collapse it; recording not-estimable as a negative is an error this project has already had to
correct twice.

## Gating tests — both required before any result is used

1. **Agreement with `insert` where both apply.** Elements with an empty site AND a relocated copy
   should get the same boundary from both modules. On our corpus that cross-check set is the 47
   elements found by both methods (93 after flank-haplotype expansion). Base-pair agreement on those
   is the headline validation figure.
2. **Held-out empty sites.** Take elements that DO have an empty site, hide it, call the boundary by
   `relocate` alone, and compare. This gives base-pair accuracy against a gold standard *without*
   requiring the two methods to find the same elements — the right validation, because
   presence/presence is supposed to reach elements presence/absence cannot.
3. **Head-to-head against the k-mer route.** Run both on the same elements to measure how many of the
   existing relocation calls were registration artifacts (defect 2 above). Until this exists, every
   count from the k-mer route is provisional.

Test 2 is the paper's methods figure. Test 3 is the one that tells us whether the current numbers
survive.

## Status

Nothing implemented yet. This document is the design; the module does not exist.
