# gapmini — 2 genomes, 12 captains, 50 s per arm

A/B harness for anything that touches the WALK. `./ab.sh` runs both arms and diffs the calls.

    cd fixtures/gapmini && ./ab.sh        # ~2 min total

## Why these two genomes

`cocsat1` + `bipsor2` are *Cochliobolus sativus* and *Bipolaris sorokiniana* — the teleomorph and
anamorph of ONE fungus, in starbase as two genomes. Two properties make this the right gap fixture:

1. **All the assembly gaps live here.** 3.48% N in both (1,196,549 bases each — the identical count
   is itself evidence they are the same assembly data). Every `assembly_gap` warning in the parent
   `goldmini` fixture came from this pair.
2. **Ground truth is free.** Same organism, so **any `DIFFERENT_SITE` is a false positive**, in
   either arm, without needing a curated answer.

## What the --gapresume A/B found, 2026-08-15

    base    50 s   16 rows   12 SAME_SITE  4 ONE_SIDED
    resume  68 s   16 rows   12 SAME_SITE  4 ONE_SIDED
    crossings=16  refused=22  crossedBp=80,000
    base_only=8   resume_only=8

**Identical call census, and 8 of 16 rows still differ** — a diff keyed on counts would have called
this "no change". The difference is entirely in the coordinates:

| shift in srcEnd | rows |
|---|---|
| +277,118 to +881,047 bp (median +816,867) | 8 |

Every one on a `SAME_SITE` call, on a genome pair that is the same fungus. There is no divergence to
find, so an 881 kb extension is pure over-extension: gap-resume removes the assembly gap that was
stopping the walk, and it runs on.

Reciprocal symmetry confirms it: `bipsor2_EMD65860.1` and `cocsat1_310320` both shift +279,274;
`EMD66121`/`24257` both +881,047. Four loci, both directions, identical magnitudes.

**Verdict: `--gapresume` stays OFF.** This is the Parastagonospora over-extension in miniature (99%
of walks there, median span 344 kb, 66 co-linear anchors) — walks run away exactly where there is no
divergence signal to stop them, and gap-resume removes one of the last things that would.

The conditional worth testing later: gate resume on `flankPid` being LOW, so the walk only crosses a
gap when the flanks have actually diverged. Same rule that catches duplicate assemblies.

## Known artifact this fixture reproduces

4 `ONE_SIDED` calls with `sideCallL=FLANK_ABSENT` and `flankPidL=100.000` over a 429 bp alignment,
carrying `L:assembly_gap`. The flank is 100% identical and present; the alignment merely stopped at a
gap, and `FLANK_ABSENT` reads that as evidence of movement. Reproduces on a genome vs a byte-identical
copy of itself (`goldmini/selftest`), so it cannot be biology. 20% of `FLANK_ABSENT` sides in the full
gold bundle have flankPid >= 99%; 0% in the more diverged Paracoccidioides set.
