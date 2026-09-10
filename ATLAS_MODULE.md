# `starfish atlas` — annotate a region against the Starship gene atlas

`relocate` added a module and the family library added a database. This adds the command that puts
them in front of somebody who has one region and a question about it: *what is in this thing, and
which of it is worth knocking out?*

    starfish atlas -a ome2assembly.txt -g ome2gff.txt -P proteins.faa \
                   -r ctg01:412000-566000 -x myelement -o atlasOut/

Out comes a gene table, every hit behind every call, a warning list, and one self-contained HTML
page per region showing the element and its flanks with each gene coloured by what its hit means.

## What it is for

Every other element-finding command in starfish starts from a captain and works outward. This one
starts from a span somebody already has — from `summarize`, from a paper, from a manual inspection —
and asks what the reference libraries say about the genes in it. It is deliberately the only command
that accepts a boundary it did not compute, which is why so much of it is about telling the user
when that boundary looks wrong.

## The two things it will not let you get wrong

**1. A hit's meaning depends on which library produced it.** starfish ships six machinery profiles.
Scored against the controlled specificity test in [FAMILY_DB_DESIGN.md](FAMILY_DB_DESIGN.md) —
species sign test over 1,169 species — only two of them discriminate:

| family | sp_enrich | sign_p | what a hit means |
|---|---|---|---|
| `tyr` | 12.32 | 2.7e-255 | the anchor; defines an element end |
| `d37` (DUF3723) | 6.85 | 4.4e-46 | Starship-specific |
| `nlr` | 1.11 | 1.00 | nothing about Starship membership |
| `plp` | 0.93 | 1.00 | nothing about Starship membership |
| `fre` | 0.99 | 1.00 | nothing about Starship membership |
| `myb` | 0.92 | 1.00 | nothing about Starship membership |

Four of the six occur inside elements at the genome background rate. All six are still searched,
because a labelled negative control is worth having and because users expect starfish's own markers
to appear — but the category a gene is drawn and sorted by carries the **verdict**, not the profile
name. The same split applies to the 93-family library: `starship_specific.hmm` passes the test and
`starship_enriched_notsig.hmm` does not, so its members are `enriched_candidate`, never a result.

The categories, in the order a gene is assigned to the first one it qualifies for:

| category | source | what it licenses |
|---|---|---|
| `captain` | YR / DUF3435 | an element end, and the frame everything else is measured in |
| `starship_specific` | `d37`, or a 93-library family with `starship_specific=yes` | a claim about Starship content |
| `atlas_enriched` | atlas family with `dir_IN_UP=IN` and `p_IN_UP<0.05` | a claim about Starship content |
| `enriched_candidate` | `starship_enriched_notsig`, or `not_estimable` | a hypothesis |
| `atlas_family` | any other atlas family | that the protein is not novel |
| `not_discriminating` | `fre`, `nlr`, `plp`, `myb`, or a failing 93-library family | nothing |
| `unassigned` | no hit | nothing, and **not** absence |

**2. A region without a terminal captain is reported, not repaired.** A Starship's captain sits
inside the element at one end. `--captainDist` (default 30,000) is how far from an end the captain is
allowed to be before the report says so:

| warning | what it means |
|---|---|
| `NO_CAPTAIN` | none anywhere in the region or its flanks. Nothing is oriented; UP, DOWN and relpos stay genomic and every output says so. |
| `CAPTAIN_IN_FLANK` | the only captain is outside the span you gave. The boundary is probably too tight. |
| `CAPTAIN_NOT_TERMINAL` | the captain is more than `--captainDist` from either end. Boundary too loose, two elements, or a nested insertion. |
| `MULTIPLE_CAPTAINS` | more than one inside. Any single element frame drawn over them is a simplification. |
| `FLANK_CLIPPED` | the flank ran off the contig. A short flank is not an empty flank. |
| `NO_FLANK_GENES` | nothing distinguishes element content from local genome content. |
| `NO_SPECIFIC_CONTENT` | not one gene inside hits a library that discriminates. The span is not supported as an element by content alone. |
| `SPARSE_ANNOTATION` | under 10% of genes inside hit anything. Usually a protein fasta that does not match the gff. |

None of these stop the run. All of them appear at the top of the HTML page and in
`<prefix>.summary.txt`.

## Orientation

The atlas measures position as `relpos`, 0 at the **captain end** of an element and 1 at the far end,
and calls the captain-side flank **UP**. Neither can be known before the search, so `main/atlas`
writes UP and DOWN in genomic order and `aux/atlas-report.py` re-orients them once the captain is
found. A region with no captain is left in genomic order and labelled `oriented=genomic`, because a
relpos measured from an arbitrary end is not a weaker version of the real number — it is a different
number that looks identical.

## Output

| file | what is in it |
|---|---|
| `<prefix>.<region>.html` | the report: track, warnings, filterable gene table, every hit on click |
| `<prefix>.<region>.svg` | the same track, standalone, for a figure |
| `<prefix>.genes.tsv` | one row per gene: coordinates, window, relpos, distance to the captain, category, call, hit statistics, family verdict, KO rank |
| `<prefix>.hits.tsv` | **every** hit that passed threshold, not only the one shown as the call |
| `<prefix>.summary.tsv` | one row per region, machine-readable, including the warning codes |
| `<prefix>.summary.txt` | the same thing for a human, as printed to the terminal |
| `<prefix>.tags.tsv` | `geneID → tag`, which is what `starfish locus-viz --tags` consumes |
| `<prefix>.*.domtbl`, `<prefix>.atlas.m8` | the raw search output behind every call |

`KO rank` sorts the table into an order somebody can act on: 1 is the captain (knock it out and you
are testing mobilization itself), 2 and 3 are Starship-specific and atlas-enriched families inside
the element, 4 is candidates, 5 is everything else inside, 6 is the flanks.

## The atlas database is optional and separate

Without `--atlas` the command searches only what ships in `db/`, which is the curated set: the
captain profiles, the five machinery markers, and the 93 families. That runs offline with nothing
but hmmer, and it is enough for the captain, the machinery and the 39 specific families.

`--atlas` adds the full family atlas — 12,284 families over the Starship windows, most of them
NOVEL, each with its own enrichment, breadth and position verdict. It is a diamond database plus a
metadata table, built together by `aux/build-atlas-db.py`, and it is not in this repository because
the representative sequences are 30 MB and change with the clustering:

    python3 aux/build-atlas-db.py --reps family_reps.faa --master family_master.tsv --out atlas_v1

**The trap the builder exists to catch:** a family key IS a representative protein id, so a metadata
table and a rep fasta from two different clustering runs join happily and return a small, well-formed,
wrong answer. The builder refuses to build unless every family it keeps has a sequence, and stamps
the shortfall into the metadata header if you override it with `--allow-partial`.

## Dependencies

`hmmsearch` always; `diamond` only with `--atlas`; python3 for the report. No R, no browser, no
network, and the HTML page loads nothing from outside itself.

## Testing

`fixtures/atlasmini/` is one contig carrying real reference proteins at chosen coordinates, read as
three different boundaries over the same element so that all three captain-placement warnings fire in
one run. Rebuild it with `python3 fixtures/atlasmini/build.py`.
