# relocate HTML output — design spec

What ships with starfish when a user runs `relocate`. Not paper figures; the tool's own output.

Status: panels built and working on real data. **Scale is unsolved and is the blocker.** This
document exists because the measurements below change the design, and they were taken after the
panels were written rather than before.

---

## 1. What relocate actually emits

Read from `main/relocate`, not inferred:

| file | content |
|---|---|
| `.relocate.stats` | 55 columns, one row per (captain, target contig) comparison |
| `.relocate.bed` | one interval per captain |
| `.relocate.viz.bed` + `.viz.list` | carries the **captain's position** per locus |
| `.relocate.absent` | the failure channel — captains that could not be tested |
| `.captains.tsv` / `.json` | one row per captain **including untested ones** |
| `*.fna` | chunk/flank intermediates |

**Not one of them carries a gene.** relocate measures boundaries. Gene models, BUSCO and
orthogroups are therefore **optional user inputs** (`--gff`, `--busco`, `--groups`), and their
absence is stated on the page rather than drawn as an empty locus.

**Draw per-captain facts from `.captains.tsv`, never by re-aggregating `.stats`.** Re-aggregation
overstates failure **1.8×** (25.3% row-level vs 14.1% captain-level) because resolvability is a
property of the *target*: 42.3% of captains are unscorable against some targets and callable
against others. A row-level rate answers a different question than the reader assumes.

---

## 2. Scale — measured, and it fails

Synthetic corpus-scale input, 157,253 rows on the real 55-column header:

| mode | result | verdict |
|---|---|---|
| single page | **313 MB**, 2.2 GB peak RSS | unusable — no browser opens this |
| multi-page | **~160,749 files** projected | unusable as a shipped artifact |

Multi-page on a 2,000-row slice: 2,046 pages, 36 MB, 0.59 s. Linear, so the projection is a
rate, not a guess.

**Caveat on the projection:** the synthetic gives every row its own captain. Real production is
157,253 rows over ~40,689 captains, so the true file count is nearer **~44,000** (1 index +
3,495 genome pages + ~40,000 captain pages). Still far past what should be written by default.

**Neither mode is shippable as the default.** That is the finding.

---

## 3. The design that follows

### 3.1 Default output is tiered, not exhaustive

- **Index**: run-level panels + a table of **query genomes**, never of captains. 3,495 rows is a
  page; 40,000 is not.
- **Per query genome**: its captains, sortable, each linking to a captain page *if one exists*.
- **Per captain**: written only for captains that reached a **call** — a tier above `NOT_A_CALL`.
  A captain with no call is a row on its genome page, not a document.

This is a **coverage decision and must be stated on the index**, with the count of captains that
did not get a page and why. An output that silently omits the unscorable majority would make a
tool that reports its denominator look like one that succeeds on everything — the exact failure
`insert` has, whose success-only channels make a 25%-coverage tool appear 100% successful.

`--all-captains` forces the exhaustive write for anyone who wants it.

### 3.2 Streaming, not accumulation

2.2 GB peak RSS comes from holding every row. The renderer should group by captain on a single
pass and emit per-captain pages as it goes.

### 3.3 One command, no separate step

`relocate --html` rather than a remembered aux invocation. An output nobody generates is an
output nobody reads.

---

## 4. Panels, and what each refuses to do

Every refusal below is load-bearing and was added because the alternative reads as a result.

| panel | refusal |
|---|---|
| assembly limits | "ran off a contig edge" is not evidence of anything |
| confidence tiers | `NOT_A_CALL` is the absence of a measurement, never a negative result |
| **known haplotypes** | *no link* ≠ *no haplotype*; link coverage printed, `WEAK` under 25%; coherence renders **in the same cell** as the species span |
| evidence signature | insert and relocate are **disjoint by construction** — separate rows, separate legends, never one axis |
| where else is this element | only `DIFFERENT_SITE`/`_WEAK` count as loci; "not established" gets its own column |
| locus anatomy | one scale across all loci of a captain; flanks drawn from **what aligned**, not the window searched |
| flank divergence | identity plotted **against alignment length** — 100% over 429 bp and over 12 kb are different claims |
| per-captain lanes | fill means measured; an unmeasured side gets a chevron and **no terminal tick** |

**Filters state their own denominator.** Nothing is hidden by default and the readout reads
`showing 0 of 2 · 2 hidden by this filter`. A filter defaulting to hide `UNSCORABLE` would turn
relocate into insert.

---

## 5. Open, in priority order

1. **Scale** (§3) — the blocker. Nothing else ships without it.
2. **`.relocate.absent` is not rendered.** relocate has the failure channel `insert` lacks and the
   HTML currently ignores it. Rendering it is the single strongest honesty feature available.
3. **`.captains.tsv` view** — needs a post-fix run; current corpus files predate the collection fix.
4. **Downloads** — TSV/JSON per view.
5. **A genuine end-to-end demo** (`aux/demo-pipeline.sh`, container built) so gene arrows,
   BUSCO and insert render from one real run rather than three sources.

---

## 6. Inputs a user supplies, and what each unlocks

| flag | unlocks | absent behaviour |
|---|---|---|
| `--gff` | gene arrows | stated; loci drawn as spans |
| `--busco` | per-locus density strip | omitted |
| `--groups` | link ribbons + syntenic shading | omitted; criterion printed when present |
| `--insert` | empty-site signature | insert's silence is never a negative result |
| `--hapdb` | known-haplotype lookup | stated as not-looked-up, never as "novel" |
| `--viz` | captain landmark | defaults to the sibling `.viz.bed` |

`master_starfish.tsv` is accepted directly for `--gff` and colours arrows by machinery **role** —
with the caveat that it carries only the six tracked idtags, so *a locus drawn with two arrows has
two machinery genes, not two genes*.
