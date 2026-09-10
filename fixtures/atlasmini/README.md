# atlasmini — the `starfish atlas` fixture

One contig, 24 genes, three boundaries over the same element. Rebuild with:

    python3 build.py

## What is real and what is not

**Real:** every protein. The captain is a reference from `db/YRsuperfamRefs.faa`, DUF3723 / FRE /
NLR / PLP come from the matching `db/*.mycoDB.faa`, the SDF families from
`db/starship_specific.refs.faa` and `db/starship_enriched_notsig.refs.faa`, and the 16 background
genes are BUSCO single-copy orthologues. Those are the correct negative control: they are core
genome by definition, so a Starship library that lights them up is over-calling. In the current
build none of them hit anything.

**Not real:** the contig sequence (random ACGT, fixed seed) and the coordinates. Neither is read by
anything except contig length and gene position — no nucleotide analysis happens in this module —
and choosing them is what lets one fixture exercise every captain-placement branch.

## The three regions

All three are the same element read with a different boundary, which is the mistake the module
exists to catch. The captain is `atlasmini_g010` at 51,000-53,500, midpoint 52,250.

| region | span | captain sits | expected |
|---|---|---|---|
| `atlasmini_good` | 50,000-200,000 | 2,250 bp inside the begin edge | no captain warning |
| `atlasmini_deep` | 20,000-200,000 | 32,250 bp in, past the 30 kb default | `CAPTAIN_NOT_TERMINAL` |
| `atlasmini_offside` | 60,000-200,000 | in the upstream flank | `CAPTAIN_IN_FLANK` |

## Run it

    mkdir -p out
    starfish atlas -a fixtures/atlasmini/ome2assembly.txt \
                   -g fixtures/atlasmini/ome2gff.txt \
                   -P fixtures/atlasmini/atlasmini.faa \
                   -b fixtures/atlasmini/regions.bed \
                   -x atlasmini -o out/

## One result worth knowing about

The `fre` and `plp` reference proteins do not come back as `fre` and `plp`. Both hit an SDF family
harder than they hit their own marker, so the call is the SDF family and the marker hit drops to
rank 2 in `hits.tsv`. That is the intended behaviour rather than a fixture artefact: the SDF call is
the informative one, and `fre` and `plp` do not discriminate Starship membership at all. `nlr` has no
competing SDF hit and stays `not_discriminating`, which is the branch that keeps that path covered.

`build.py` needs a set of core-genome proteins for its background genes and looks for a BUSCO
protein set on the machine that built it. Point the `BUSCO` constant at any single-copy orthologue
set to rebuild elsewhere.
