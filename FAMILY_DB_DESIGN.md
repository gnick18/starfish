# Starship family HMM library — a second shipped database for `starfish annotate`

`relocate` adds a module; this adds a **database**. Both plug into interfaces starfish already has:
`annotate` takes any `-p <profile HMM>` / `-P <reference proteins>` / `--idtag` triple, so a new family
library needs no code change — it needs curation, and a verdict attached to every model.

## Why a second database, and why it is a correction rather than an extension

starfish ships six machinery profiles: `tyr`, `nlr`, `plp`, `fre`, `myb`, `duf3723`. Scored against
the controlled specificity test on this corpus (species sign test over 1,169 species; the verdict is
the sign test alone — `hap_support` passes 92 of 93 and therefore filters nothing):

| family | sp_enrich | sign_p | verdict |
|---|---|---|---|
| `tyr` | 12.32 | 2.7e-255 | anchor (positive control) |
| `d37` (DUF3723) | 6.85 | 4.4e-46 | **specific** |
| `nlr` | 1.11 | 1.00 | no |
| `plp` | 0.93 | 1.00 | no |
| `fre` | 0.99 | 1.00 | no |
| `myb` | 0.92 | 1.00 | no |

**One of the five non-captain markers survives.** The other four sit at enrichment ~1.0 — they occur
inside Starships at the genome background rate, so a hit carries no information about Starship
membership. That is the argument for this library: it is not only 87 additional families, it drops
four shipped markers that do not discriminate.

## The two tiers, and the line between them

`starship_families.meta.tsv` carries the verdict for all 93 models. Two databases are cut from it:

- **`starship_specific.hmm`** — 40 models: 33 SDF + 5 TDF + `d37` + `tyr` as anchor.
  These pass the species sign test. Use this one for any claim about Starship content.
- **`starship_enriched_notsig.hmm`** — 30 models: fold-enrichment >= 2 but the sign test does NOT
  reach p<0.05. **These are candidates, not results.**

Naming matters here and was got wrong once. There is no "enriched AND significant but not specific"
group: `species_pass` and `starship_specific` are the same call (the sole family passing the test
without a `yes` is `tyr`, excluded as the anchor), and **all 52 non-specific families have
sign_p >= 0.05**. So tier 2 is `enriched_not_significant` — calling it "significant" would
misdescribe every model in it.

The remaining 23 families are neither, and stay in `all93_families.hmm` only.

## Why ship the failing families at all

They are the control. A library containing only the discriminating families has no internal baseline
showing that the specific ones behave differently, and the specificity result loses its own
comparison. Filter at CLAIM time, not at build time — a filtered library silently freezes whichever
verdict was current when it was built, and this verdict has already been revised once (an earlier
zone-fold table called 48 of 73 specific; the controlled test calls 39 of 93).

## Traps carried from the source tables

- **Two specificity numbers exist.** `family_starship_specificity_v2.tsv` says 48/73 (zone-fold,
  uncontrolled). `family_specificity_controlled.tsv` says **39/93** and is the defensible one.
- **`all93_families.hmm` holds 94 models for 93 families** — `nlr` is duplicated. Count models and
  you will be one over.
- **SDF045 is `not_estimable`, not `no`.** n_species=4 cannot reach p<0.05 on a perfect split, so the
  test was structurally incapable of passing. A missing measurement is not a failed one.
- Reference proteins: 67 SDF reps from `dark_family_reps.faa`, 20 TDF reps from
  `tail_family_reps.faa`, and `d37`/`tyr` draw on the container's own `duf3723.mycoDB.faa` and
  `YRsuperfamRefs.faa`.

## Usage

    gunzip -k db/starship_specific.hmm.gz
    starfish annotate --assembly ome2assembly.txt --gff ome2gff.txt \
      -p db/starship_specific.hmm -P db/starship_specific.refs.faa \
      --idtag sdf -x <prefix> -o out/

`annotate` predicts with metaeuk, so this finds genes **de novo** — including genes absent from the
genome's GFF. That is the point: the 93 families had only ever been searched against existing
proteomes, which cannot contain starfish's own de novo calls.
