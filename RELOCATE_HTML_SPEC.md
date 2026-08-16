# relocate HTML output — design spec

> ## SCOPE (Grant, 2026-08-16): this is an OPTIONAL, USEFUL GUI. Nothing more.
>
> The real deliverables are relocate's tables — `.stats`, `.bed`, `.absent`, `.captains.tsv`.
> Those already exist, are correct, and are what any analysis should be built on. **This HTML is a
> convenience layer over them and must never become a dependency.** A user who ignores it loses
> nothing.
>
> **I over-built what follows.** Sections 9 (hosting) and 10 (three modes) design a platform for
> something that should be a directory of files you can open. They are kept as recorded thinking,
> **not as a plan**, and are DEFERRED.
>
> **What the scope actually implies, and it collapses most of the above:**
>
> 1. **Precompute to JSON beside the existing outputs.** Measured: 183 B/row against 2,355 B/row as
>    markup. Per query genome that is 3,495 files of ~8 KB — the file-count problem was only ever
>    the per-CAPTAIN grain (40,689), and nothing requires that grain.
> 2. **No custom server needed.** `python -m http.server` in the output directory already works and
>    is a command every user has. If the pages fetch their JSON slices, "run a local server
>    yourself" costs us **zero lines of code** — it just has to not be broken by being served.
> 3. **Small runs stay one self-contained file**, slice inlined, no fetch, no server. That is the
>    common case and the one that gets shared.
> 4. **Nothing is hosted** until someone asks twice.
>
> The one thing that survives from the long version unchanged: the panel refusals in §4. Those are
> about not misrepresenting the input, and they cost nothing to keep at any scale.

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

## 3. The redesign — the page is a RENDERER, not a rendering

The 313 MB is not waste to be trimmed. It is the architecture: the tool serialises every
comparison into SVG markup, so the drawing IS the file. Measured decomposition of a real page:

    SVG markup                    72.5%   (rect 25.6, text 19.1, title 7.5, circle 5.4)
    repeated inline presentation  29.3%   of the whole page, 5,428 attributes
    every comparison drawn TWICE          per-captain lanes AND locus anatomy

Fixing the waste does not rescue it: 29% off 370 MB is still 260 MB. The volume is the problem.

### 3.1 Ship the data, draw in the browser

Only 17 of the 55 columns are ever drawn. Carrying those as JSON and building the SVG client-side,
measured on the same 117-row page:

| | per row | at 157,253 rows |
|---|---|---|
| current, pre-rendered SVG | 2,355 B | **370 MB** |
| compact JSON, drawn fields | **183 B** | **28.8 MB** |
| gzipped | 37 B | 5.8 MB |

**12.8× smaller before tiering, 64× gzipped.** And it composes with §3.2: a per-genome page
carries only its own slice — **8 KB** at the corpus average of 45 rows per genome.

This also removes the double-draw for free. With one data payload, the lanes and the anatomy
become two VIEWS over the same rows rather than two serialisations of them, and adding a third
panel costs nothing on disk.

### 3.2 Tiered pages, and the coverage decision stated

- **Index**: run-level panels + a table of **query genomes**, never of captains. 3,495 rows is a
  page; 40,000 is not.
- **Per query genome**: its own JSON slice, its captains, links to captain pages where they exist.
- **Per captain**: written only for captains that reached a **call** — a tier above `NOT_A_CALL`.

That omission is a **coverage decision and must be stated on the index**, with the count of
captains that got no page and why. Silently dropping the unscorable majority would make a tool
that reports its denominator look like one that succeeds on everything — exactly `insert`'s
failure, whose success-only channels make a 25%-coverage tool appear 100% successful.
`--all-captains` forces the exhaustive write.

### 3.3 Presentation in CSS, not on every element

29.3% of the page is `fill=`, `fill-opacity=`, `stroke-width=` repeated per element. Client-side
drawing makes this free — the classes exist once in the stylesheet and the JS attaches them.

### 3.4 Streaming, and one command

2.2 GB peak RSS comes from holding every row to render it. Emitting a JSON slice per genome needs
one grouped pass and no accumulation. And it should be `relocate --html`, not a remembered aux
step: an output nobody generates is an output nobody reads.

### 3.5 Ribbons: a budget, not a locus cap — and the user re-anchors

Ribbon cost is **genes x loci**, not loci, so a locus cap is wrong in both directions. Measured:

| loci | machinery-only track | full GFF3 |
|---|---|---|
| 2 | 1 ribbon | **20 ribbons** |
| 4 | 3 ribbons | **60 ribbons** |

Four loci is trivial with the machinery track and 5.7 KB with a real annotation. So:

1. **Default anchor is the SOURCE locus**, ribbons drawn source-to-each-target. Linear in loci,
   never all-vs-all — n-1 comparisons, not n(n-1)/2. This is ClusterBlast's model and it is what
   the panel already does.
2. **Budget on ribbons drawn, not on loci shown.** All loci keep their tracks; only the linking is
   capped. Dropping a locus silently would be a coverage decision; dropping a *link* is a legibility
   one, and the two must not be confused.
3. **When the budget binds, the panel says so and offers the raise** — "showing 200 of 640 links;
   show all". Same rule as the row filters: the readout carries its own denominator.
4. **Click any locus to re-anchor.** That is not a smaller version of the default view, it answers a
   different question: *how does THIS locus compare to the others* rather than *show me fewer*.

Client-side rendering makes 3 and 4 nearly free — ribbons are derived from gene lists already
loaded, so re-anchoring is a redraw with no new data and no new file.

**THE BUDGET IS ARITHMETIC, NOT A GUESS — corrected after checking an older run.** I first wrote
that this could not be sized without a corpus run. Wrong: a captain cannot appear in more target
loci than there are target genomes, so the worst case is bounded by the run's own parameters,
which the run already knows.

| run | target genomes | max loci observed |
|---|---|---|
| gold bundle | 37 | 4 |
| `vsinsert_out` (885 rows, 307 captains) | 7 | **7 — every genome** |

`vsinsert_out` is the informative one: its maximum equals its genome count, i.e. the bound is
reached in practice. So for a run against N targets the worst case per captain is

    ribbons_max = (N - 1) x genes_per_locus

At Aspergillus scale (~200 targets, ~20 genes with a full GFF3) that is **~4,000 ribbons ≈ 380 KB
for a single captain** — which is the number the budget exists for, and it is computable at render
time from N rather than waiting for a corpus run to reveal it.

Two consequences: the panel can **warn before drawing** rather than after, and the default budget
can scale with N instead of being a constant tuned to whichever bundle was handy.

### 3.6 What this does NOT change

Every refusal in §4 is a property of the panels, not of how they are serialised, and each must
survive the port. A client-side renderer makes it *easier* to silently drop rows — a filter that
never emits them is invisible in a way a missing `<rect>` is not — so the denominator readout
(`showing 0 of 2 · 2 hidden by this filter`) becomes more load-bearing after this change, not less.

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

---

## 7. The genome home page — spec

Grant's design. One page per query genome; the entry point a user actually lands on.

**Layout, top to bottom**

1. **Genome name.**
2. **Captains found**, each labelled with its **provenance**:
   - `de novo` — called by `starfish annotate` (metaeuk + HMM), ID shaped `<ome>_tyr12`
   - `in annotation` — matched a gene already in the user's GFF, ID shaped `<ome>_GCB28271.1`

   Stated, not interpreted. A de novo captain is not worse evidence; it is a different provenance
   and the user decides what to do with it. **Measured on the local runs: 55 of 401 (14%) de novo.**
3. **Structural clade per captain**, from the published 3D-tree groupings
   (`capfold/clade_map.tsv`, 40,689 captains; readable labels via `results_2026-08-12/clade_names.tsv`
   — **join on `clade`, never on `label`**, and `*` marks a plurality call, not a pure one).
   Coverage on local runs: **397 of 401 (99%)**, 125 distinct SCs. The 4 without one are shown as
   *no SC assignment*, never as unclassified.
4. **An antiSMASH-style track**, one button per captain, positioned along the contig.
5. **Click a captain →** its evidence:
   - **insert**, **relocate**, or **neither** — and *neither is displayed*, not hidden. But
     "no evidence" is **four** facts, not one, and collapsing them undoes the distinction the rest
     of this page exists to keep:

     | state | means | remedy |
     |---|---|---|
     | insert **silent** | **UNOBSERVABLE** — insert has no failure channel | none available |
     | relocate **asked, not resolved** | see substructure below | depends on the reason |
     | relocate **SAME_SITE** | asked, resolved, **no movement** | none needed — a result |
     | relocate **DIFFERENT_SITE**/`_WEAK`/`PARTIAL_COPY` | positive evidence | — |

     **The unresolved row has substructure and it must be shown**, because the reasons have
     different remedies. Present in local data:

     - `FLANK_UNTESTABLE` (860 sides) — no sequence to measure; the assembly ran out
     - `FLANK_ABSENT` (72) — flank searched, not found
     - `unresolvedReason=flank_window_truncated` (62) — the contig ended inside the window

     **Not yet in any local output**: `FLANK_REPETITIVE` (measured, but the flank is scattered so
     it localises nothing) and `both_sides_uninformative`. Those come from the gated arms. **The
     page must treat their absence as "not yet emitted", never as "does not occur"** — the same
     rule as everywhere else here, and the reason to write the renderer against the vocabulary
     rather than against the values that happen to be present.

     **insert is upstream v1.1.0 and untouched** (`git log -- main/insert` → `2e9967b`), with 24
     bare drop sites and no record at any of them. A failure channel is planned but not before the
     corpus lands, and it is a classification job rather than a print statement: a channel that
     lumped 24 reasons into one bucket would recreate the problem at lower resolution. **Until
     then the page cannot manufacture a distinction the tool does not record** — and a home page
     built around these states will not need rearranging when insert gains its own.

   - the **extracted locus** around it, with the core domains we searched for highlighted and the
     captain highlighted.
6. **Zoomable, clickable browser** over that locus.

**Why this composes with §3 rather than fighting it.** The client-side architecture is a
precondition, not an optimisation: a zoomable browser needs the data in the page as *data*, and
re-rendering on zoom is impossible against pre-serialised SVG. Building the browser first would
force the port anyway.

**What is already reachable**, so this is not blocked on new data: captain IDs and coordinates
(`.relocate.bed`, `.viz.bed`), provenance (ID shape), SC (`clade_map.tsv`), domains and roles
(`master_starfish.tsv` `idtag`/`target_id`), evidence (`.relocate.stats`, `.relocate.absent`,
`.insert.stats`).

**Open question for implementation:** an existing open-source genome browser (Grant suggested
ResearchOS's) versus a minimal purpose-built track. The bar is that it must stay **self-contained
with no network fetch** — every current page is one file with no CDN, and a browser that needs a
server would break that. Evaluate before adopting.

---

## 8. The haplotype database browser — a SEPARATE, SHIPPED site

Grant's call, and it fixes a lifetime problem as well as a layout one.

**Why separate is the correct split, not just a tidier one.** The two surfaces have different
lifetimes and different scopes:

| | genome pages | haplotype browser |
|---|---|---|
| scope | **this run** — the user's captains, evidence, loci | the **reference corpus** |
| lifetime | regenerated every run | **shipped once**, identical for everyone |
| content | depends entirely on the input | depends on nothing the user supplies |

Embedding the browser in the genome page would regenerate **2,898 pages per user run** to produce
a byte-identical result each time. Worse, it would make a shipped reference look like a property of
the run that displayed it.

**Sized, and it is small.** The whole index is **0.22 MB for 5,776 haplotypes — 38 bytes each**
(0.02 MB gzipped), so one searchable page can hold the entire database with no paging and no
fetch. Searchable on haplotype id, **1,037 species**, genus, coherence state, element count.

**Structure**
- `haplotypes/index.html` — the search page, full index inline, client-side filter
- `haplotypes/hap00094.html` — per haplotype; already built (`haplotype-browse.py`)
- shipped with the tool; **not** regenerated by `relocate --html`

**The link direction is one-way and that is the point.** A genome page resolves a user's captain
through the coordinate-overlap lookup (**2,944 links** in the shipped set) and links *out* to the
haplotype page. The lookup is per-run; the target is shipped. Nothing in the browser knows or
cares that a run happened.

**What must not be lost in the split.** Every refusal already in the browser stays: *no link* is
not *no haplotype*; link coverage prints per row with `WEAK` under 25%; coherence renders in the
**same cell** as the taxonomic span; a provisional element set says so on **every** page, not only
the index, because pages get shared individually.

**One thing the split makes newly possible.** Because the browser is independent of any run, a
user can consult it *before* running anything — "has anything like this been seen?" — which is the
question the mover dictionary was for, minus the circularity of building it from our own calls.

---

## 9. Hosting — what can go on a companion site, and what must not

Grant raised hosting the site (ResearchOS companions). **The §8 split is exactly the line**, which
is some evidence the split was drawn in the right place:

| | hosted? | why |
|---|---|---|
| **haplotype browser** | **yes** — good candidate | run-independent, identical for everyone, ours to publish |
| **genome pages** | **no, local by default** | they *are* the user's unpublished genome |

**The privacy requirement is already on record and predates this.** The contribution model is that
a user "can offer to add theirs by sending in some metadata, or keep it private and only local".
A per-run page is derived from an unpublished assembly; publishing it by default would invert
that, and no output of this tool should make disclosure the path of least resistance.

**The rule that makes hosting safe: LINKS YES, FETCHES NO.**

A link the user clicks is a choice they make. A `fetch()` on page load is a **silent disclosure** —
it tells the host which haplotype a user is looking at, and by extension something about the genome
they are analysing, before they have decided to share anything. Every current page is one file with
no network access at all, and that property is worth keeping even once a companion site exists:

- genome page → haplotype page: a **hyperlink**, resolved only on click
- no page fetches data from the host to render itself
- no analytics, no beacons, no font or CDN loads — the CSP-equivalent discipline the pages already
  follow by construction

**Offline must stay a first-class mode, not a degraded one.** A tool whose output only works with a
network is a tool that stops working on a cluster node, in a secure environment, or in five years.
Ship the browser locally *and* host it; the local copy is authoritative for the shipped version and
the host is a convenience.

**Versioning is the trap to design against.** A hosted browser drifts from the shipped tool the
moment either is updated, and a user whose local `db/haplotypes.sqlite` says `k510_j005_i15` while
the site has been re-clustered would get two different answers with no indication which they are
looking at. So: **the assignment id and element-set id belong in the URL and on the page**, not
implied. That is the same rule as everything else here — a haplotype is meaningless without the
clustering that produced it.

**Not evaluated yet:** I have not looked at what ResearchOS's platform requires — whether pages can
be static, what it does about versioned artifacts, whether it wants a server-side index. The bar is
above: static, no fetch-to-render, offline-capable locally, version in the URL. Worth checking
those against it before committing, rather than designing around a platform I have not read.

---

## 10. THREE MODES — and the local server is what dissolves §2

Grant: *"is a website easier than getting everything in an HTML? But we NEED a way of running a
local server yourself for the optional GUI."* The second half answers the first, and it changes
the architecture more than hosting does.

**A local server dissolves the scale problem outright.** Everything in §2 — 313 MB, 2.2 GB RSS,
160,749 files — is a consequence of having to put the whole run in files up front. A server serves
the slice that was asked for: the 157,253-row corpus becomes a query, zoom becomes a range request,
and search becomes a `WHERE` clause instead of an inlined index.

**And the "no fetches" rule does not apply to localhost.** §9's rule was about a *remote* host,
where a fetch discloses what a user is looking at. Against `127.0.0.1` nothing leaves the machine,
so the constraint that forces everything inline simply is not present in this mode.

**Zero new dependencies.** `http.server`, `sqlite3`, `json`, `gzip` are all stdlib, and starfish
already requires Python. `starfish serve` adds a mode, not a stack.

### The three modes, and what each is FOR

| mode | job | scale | network |
|---|---|---|---|
| **static HTML** | share, attach to a paper, archive | small runs; the §3 client-side port makes this practical | none, ever |
| **`starfish serve`** | the GUI: browse, zoom, search a full corpus | **unbounded** — serves slices | localhost only |
| **hosted companion** | the reference haplotype browser | fixed, ours | public, read-only |

**Not either/or, and static is not the fallback.** Static HTML is the only mode that survives
having no Python, no network, and five years — it is what you attach to a manuscript or hand to a
reviewer. The server is the only mode that handles a corpus. Each is the wrong tool for the
other's job.

**What this reorders.** §3's client-side port is still worth doing and is still a precondition for
the zoomable browser — but its *urgency* drops, because the corpus case is now served rather than
serialised. The port makes static output shareable at reasonable sizes; the server makes the corpus
usable at all. They are complementary rather than competing, and the server is the smaller build.

**One thing the server must not quietly gain.** Every refusal in §4 is currently enforced at render
time in one place. A server splits rendering across endpoints, and it becomes easy for a filter to
drop rows server-side without the denominator readout ever seeing them — the very failure §3.6
warns about, one layer deeper. **The denominator must be computed by the query that filters, and
returned with the slice**, never recomputed by the client from what it happened to receive.

---

## 11. A SESSION FILE, not a rendering cache — the cblaster/clinker pattern

Grant: *"then you can re-check or analyze the old runs with the jsons"*, and *"cblaster and clinker
do this"*. Both save a session (`clinker -s session.json`, cblaster `--session`) so re-plotting,
re-filtering and re-summarising never repeat the expensive step. That is the right model here, and
users in this ecosystem already expect it.

**It corrects §3.1.** That section said to carry "only the 17 of 55 columns that are ever drawn" —
which is a rendering cache, and it is the same mistake as storing a verdict without its inputs: a
subset chosen today encodes today's views, and the next question reads a column I dropped.

**Measured, and the full set is affordable:**

| | per row | corpus (157,253 rows) |
|---|---|---|
| drawn subset, 17 cols | 161 B | 25.3 MB |
| **full, all 53 cols** | 457 B | **71.9 MB** |
| **full, gzipped** | **35 B** | **5.6 MB** |
| (source `.stats` TSV) | — | 54.7 MB |

Full costs 2.8× the subset and **gzipped is a tenth of the TSV it came from**. There is no case for
storing a subset.

**So: `<prefix>.relocate.session.json.gz` — every column, every row, beside the existing tables.**

- **re-analysis without re-running**: new thresholds, new tiers, new panels, all offline
- **old runs stay openable** — the point Grant is making. A session from a previous corpus can be
  re-examined even after the tool changes
- **the GUI reads it**; it is not written *for* the GUI, which is why it must not be a subset

**Sessions are editable, and the DEFAULT IS SAVE-AS, NOT OVERWRITE.** Writing over a session
destroys the only re-analysable artifact of a run that may have cost 12 CPU-hours, so it must be
something the user asks for rather than something they get by not thinking about it:

- **default**: if the target exists, do not write it. Prompt for a new name where there is a TTY;
  where there is not (a script, a job), **exit non-zero naming `--overwrite`** rather than
  inventing a name. A silently auto-suffixed file is a second thing to reconcile later.
- **`--overwrite`**: explicit, and only then.

The header below is what makes an overwrite *recoverable* rather than *safe* — those are different,
and the default should not rely on the recovery.

That is cheap and correct, with one condition that costs a few lines and prevents the failure this project keeps re-finding: **the
header must say what produced it.**

```
session header:  tool version · input paths + sha256 · parameters that produced the DERIVED
                 columns · parent session id, if this one was derived from another
```

Why those four and not more: the raw columns never change under a re-score, so any derived verdict
is recoverable **as long as you know the parameters that made it**. With the header, overwriting is
safe — the original verdicts re-derive. Without it, two sessions with the same filename and
different thresholds are indistinguishable, and overwriting silently destroys the ability to
compare. **A session that cannot name its parameters is a table of opinions.**

`parent` matters because a re-scored session is not a new run and must not look like one. It is the
same distinction as `element_set`: the derived thing coexists with what it came from rather than
replacing it.

**What it cannot do, and must say so.** Gates and tiers are pure functions of the raw columns and
re-score offline. **Geometry does not** — `srcBegin`/`srcEnd` move with the walk, so a session
cannot be re-scored for anything that changes boundary-finding (`--resume`, `--length`,
refinement). A session records a run; it does not substitute for one. That belongs in the session
header beside the input hashes, not in this document.
