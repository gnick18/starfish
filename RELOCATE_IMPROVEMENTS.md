# relocate — designed improvements (2026-08-13)

Companion to `RELOCATE_DESIGN.md`, which describes what was built. This describes what to change and
why, with the measurement behind each. Nothing here is implemented except where marked.

The goal, from Grant: **make relocate trustworthy and close to `insert` in boundary accuracy for
genuinely moving elements** — not merely wider in coverage.

---

## 0. THE GOVERNING RULE: REPORT THE STRENGTH, DO NOT LAUNDER IT

Grant, 2026-08-14: *"as long as we report strength or lack thereof in our html and tables and
whatnot … it is fine. this tool cant be perfect if data isnt."*

This settles a class of design arguments that would otherwise run forever. relocate is reading draft
assemblies of real genomes; several of its failure modes are **not separable in principle**, only
reportable. Chasing a call that is right in every case means either refusing to call anything or
hiding the ambiguity inside a threshold. The rule is the opposite: **make the call, and ship the
evidence that lets a reader discount it.**

The worked example that forced the rule. A co-located block of chunks elsewhere in the target is the
evidence for `DIFFERENT_SITE`. An element straddling an **assembly join** produces a contiguous run
of chunks on one other contig of that genome — *the tightest, lowest-multiplicity block the
statistic can produce*, and a pure artifact of where the assembler broke. Measured: 2,822 of 2,831
`truncated_by_assembly_join` sides carry ≥3 elsewhere-chunks (mean 36.35, none with zero). No
density statistic can tell that from a real relocation, because at the level of the statistic they
are the same shape. So the `assembly_join` guard stays, AND the outputs say when it fired.

### What "report the strength" means concretely

Every artifact — `.stats`, `captains.tsv`, `captains.json`, the HTML — carries the evidence a call
rests on, not just the call:

| field | what it tells the reader |
|---|---|
| `tier` | GOLD / PROVISIONAL / REPORT_ONLY / NEGATIVE / NOT_A_CALL |
| `ewBlockL/R` | how many chunks agreed on ONE place elsewhere (the positive evidence) |
| `elsewhereL/R` | raw count; **divergence from `ewBlock` is the signature of scatter** |
| chunk multiplicity | how many places those chunks hit — high means repeat, not locus |
| `hopRejectedAmbiguous` | how often a contig hop was refused as ambiguous |
| `stopReason` per side | break / contig_edge / assembly_gap / assembly_join / tiling_limit |
| `unresolvedSide` + `unresolvedReason` | which edge is open and why |
| `flankAlnL/R` + margin | whether the flank test could run at all |
| `measuredL/R` | whether each edge was measured or inferred |

Three of these are **not currently emitted anywhere** and must be added — they are computed and then
discarded, which is the worst case, because the tool knows the answer and does not say it:

- `hopRejectedAmbiguous` — incremented in the rivals guard, referenced nowhere else in the file. Its
  firing rate is presently unmeasurable from any output.
- per-side `stopReason` — survives only as free text inside `warnings`.
- chunk multiplicity — discarded by the projection that feeds `Elsewhere_block`.

### Consequences for the HTML

`fill means measured`, and nothing else. A lane is filled only when `measuredL && measuredR`;
UNSCORABLE draws achromatic and unfilled; an open edge (CO_LINEAR / ONE_SIDED) gets a fading chevron
with **no terminal tick**, so an unmeasured edge is structurally incapable of looking like a
boundary. Colour is never the sole carrier — the palette in `aux/relocate-gne-plot.py` has two slots
that WARN on contrast, so every lane is labelled in text as well.

### What this rule does NOT license

It is not permission to ship a call whose evidence was never gathered. "Report the weakness" applies
to ambiguity that is **real in the data**; it does not cover a test that silently did not run. That
distinction is why `FLANK_UNTESTABLE` exists as its own state rather than being folded into
`FLANK_ABSENT`: absence of a measurement and a measured absence are different claims, and only the
second is evidence.

The bar, measured from the starfish NAR benchmark (Supplementary Table S1, 42 manually curated
elements, extracted to `Integration/starbase_bench/starfish_TableS1_benchmark.tsv`):

| edge | insert vs manual truth |
|---|---|
| captain-side (`beginDiff`) | **median 5 bp**, mean 249, 38/39 within 800 bp |
| distal (`endDiff`) | **median 6 bp**, mean 35, max 562, 39/39 within 800 bp |

relocate today: ~536 bp captain-side (median agreement with insert) and a **7,224 bp distal floor**
that *saturates* — per the `maxjump` comment in `main/relocate`, 30/60/120 kb windows give the same
answer, "a floor in the data rather than a fitted value".

> **CORRECTION 2026-08-14 — the 536 bp figure does not survive its own sample.** It came from
> **n = 33** pairs. A paired control set built by joining every `insert` locus to every
> boundary-claiming relocate row on captainID and requiring the same contig gives **429 elements**,
> of which **277 are DIFFERENT_SITE** (the gold arm). On those 277:
>
> | edge | median disagreement | within 800 bp |
> |---|---|---|
> | captain-side | **7,432 bp** | 94 / 277 |
> | distal | **3,196 bp** | 118 / 277 |
>
> So the captain-side edge is **worse** than the distal one — the opposite of the relationship this
> document is built around — and neither is near 536 bp. Stratifying matters: `DIFFERENT_SITE_WEAK`
> runs 17,651 / 2,699 and `ONE_SIDED` runs 551,553 / 729,548, the last of which is not an accuracy
> figure at all because ONE_SIDED never established a second edge. Pooling the classes produces a
> meaningless number; the earlier figure did not state its class.
>
> **The more useful statement of the gap is not a median at all.** Of the 277 gold pairs:
> **0% are disjoint** — relocate lands on the right locus every single time — while **57% overlap by
> less than half** (mean Jaccard 0.490). This is an EXTENT problem, not a placement problem, which
> points the remedy at where the walk terminates rather than at the search.
>
> Caveat on the control itself: it inherits `insert`'s 15 kb floor, so its median element is 92.8 kb.
> Percentage errors against a 92.8 kb element flatter relocate relative to a typical ~20 kb one, and
> the set is structurally silent on the sub-15 kb class — 29% of the corpus, which only relocate sees.
> Control set: `~/relocate_bench/insert_relocate_control.tsv`.

---

## 0. PREREQUISITE: decouple tolerance from chunk size

**Do this before any chunk-size experiment, or the experiment cannot be read.**

`--chunk` is not a resolution dial. It currently sets five behaviours at once:

    nSteps       = maxElementLength / chunk        160 -> 80    (the intended throughput win)
    maxjump      = 6 * chunk            (default)  30 kb -> 60 kb
    maxgapchunks = 6, counted IN CHUNKS            30 kb -> 60 kb of internal difference tolerated
    needBeyond   = minflank/chunk + maxjump/chunk + 2   50 kb -> 90 kb
    kNow         = startradius / chunk             10 -> 5

So `--chunk 10000` halves the query count **and** doubles the cargo tolerance **and** raises the
flank requirement. If throughput and accuracy both move, neither is attributable.

**Change:** express every tolerance in **base pairs**, convert to chunks internally.

    --maxgapbp   INT   bp of internal difference the walk may cross   (default 30000)
    --maxjump    INT   bp                                             (default 30000, NOT 6*chunk)
    --minflank   INT   bp   (already bp; keep)

with `maxgapchunks = int(maxgapbp / chunk)` computed after option parsing. Then `--chunk` moves
resolution and query count only, and a chunk-size experiment differs in exactly one variable.
This mirrors `carve_sketch_k.sh`, which made k a parameter for precisely this reason.

---

## 1. Variable-resolution tiling — coarse middle, fine edges

**Grant's proposal, and it is right: the middle and the edges have different jobs.** The middle only
has to establish co-linearity (a yes/no). The edges have to localise a breakpoint (a coordinate).
A single chunk size serves one badly.

    PHASE A  tile at --chunk (10 kb) from the captain outward to maxElementLength; walk.
             Output: a BRACKET -- the last co-linear chunk and the first non-co-linear one.
    PHASE B  re-tile ONLY that bracket at --edgechunk (500 bp); walk within it.
             Localises the break to +/-500 bp instead of +/-10 kb.
    PHASE C  existing Refine_boundary alignment pass over the fine bracket -> base pairs.

**Cost.** Phase A at 10 kb is 80 chunks/side against today's 160. Phase B adds
`2 * chunk/edgechunk` = 40 queries, and only for calls that actually reached a break. A typical
call goes 160 -> ~120 queries **and** gets a 20x better bracket.

**Why this and not a wider window.** The 7,224 bp distal floor is ~1.4 chunks at chunk=5000, and the
`maxjump` comment in `main/relocate` records that it saturates across 30/60/120 kb windows.
Resolution is set by tile granularity, not search extent — widening the window is the one remedy
already proven not to work.

**Why the proximal edge is 13x better than the distal:** the captain anchors it. The distal edge has
no anchor, which is what §3 supplies.

---

## 2. Cargo in the middle — the failure mode, with real cases

**The question (Grant):** if two copies share their ends but one carries extra cargo in the middle,
does relocate see one element, or does it stop at the cargo and call the rest flank?

**Today it stops.** `maxgapchunks 6 x chunk 5000` = 30 kb, and the code says so:
*"a cargo block larger than 30 kb will still stop the walk, and the real element-size median is
33,764 bp"* — flagged as **the one default taken from synthetic rather than real data**. When the
walk stops at an internal cargo block, that position is called the boundary: the element is
truncated and its genuine continuation is reported as flank.

**Real cases exist in starbase** — a Starship nested inside another *is* cargo in the middle. 44
container/contained pairs; the informative ones:

| container | bp | contains | contained bp | vs 30 kb tolerance |
|---|---|---|---|---|
| verdah3_s10230 | 511,117 | verdah3_s10229 | **22,868** | UNDER — walk should cross |
| aspluc12_s01818 | 268,560 | aspluc12_s01819 | **53,468** | 1.8x over — should stop |
| aspluc12_s01820 | 333,348 | s01818 + s01819 | **268,560** | 9x over — should stop |
| aspnig12_s01991 | 173,127 | aspnig12_s01992 | ~173,000 | ~6x over — should stop |

That is a **natural experiment**: known-good below the threshold and known-bad above it, in curated
data. It is the first real-data test of a synthetic-derived default.

> 🔴 **BUT IT IS NOT YET RUNNABLE, AND THE REASON KILLS EVERY OME-BASED JOIN TO STARBASE.**
> starbase and mycotoolsdb assign ome codes **independently**, so the same code is a different
> organism. Verified against starbase's `genomes` table: its `verdah3` is JGI `Verdah1` while ours is
> *V. dahliae* strain **VDG1**; its `aspmel1` is GCA_016097325.1 while ours is *A. melleus* IMV 11;
> its `aspfum13` is GCA_012656295.1 while ours is *A. **fumigatiaffinis***, a **different species**.
>
> Measured consequences: only **7 of 77** gold captainIDs appear in our captain bed; contig names
> disagree in *both* directions (ours `verdah3_MU009175.1` vs its `verdah3_scaffold11`; ours
> `aspluc12_scaffold_11` vs its `aspluc12_AP024427.1`); and aligning gold element sequences to our
> same-ome assemblies placed **5 of 110** at query coverage <0.50 and **mean identity 0.849**. 85% is
> congeneric, not conspecific — that identity is the diagnostic. The fixtures named above ran on OUR
> genomes of those codes, which are not the organisms carrying these nested elements, so their
> UNSCORABLE-heavy output says nothing about relocate.
>
> **Join on `genomes.assembly_accession`, never on `ome`** — or better, run against starbase's own
> assemblies fetched by accession, making its coordinates native and removing liftover entirely.
> Reach is bounded: of 58 gold genomes, **35 carry a GCA/GCF accession and 23 carry only a JGI
> internal id** (`Verdah1`, `Hisca1`) with no public accession to match on.

### *** THE TOLERANCE DIAL CANNOT SOLVE THIS. PROVEN, NOT ASSERTED. ***

Raising `--maxgapbp` to cross a nested block also raises what the walk will leap at a *genuine*
boundary — it is the same number doing both jobs. Measured against the starbase element-size
distribution (n=9,254: median 19,666 bp, p90 130,912 bp) versus the 44 nested blocks a walk would
have to cross (median **98,360 bp**, p90 251,311 bp, max 550,755 bp):

| tolerance | needed to cross | leaps this share of ALL elements whole |
|---|---|---|
| 30,000 (current) | — | 56.8% |
| 98,360 | the **median** nested block | **84.0%** |
| 251,311 | the p90 nested block | 96.8% |
| 268,560 | aspluc12_s01818 | **97.5%** |
| 550,755 | verdah3_s10233 | 99.9% |

**The typical nested block is 5x the typical whole element.** So no value of `--maxgapbp` both
crosses nested cargo and still stops at a real edge; the requirements are contradictory by an order
of magnitude. A "massive Starship inside another" is not an edge case needing a bigger number — it is
the case that proves the number cannot work.

**Corollary for the sweep (§7): a curve with NO elbow is a result, not a failed experiment.** For
aspluc6 the calls should keep rising while span inflates, at every tolerance, because each increment
crosses more internal structure and never reaches a stable answer. verdah1 (22,868 bp nested, under
tolerance) should show a proper elbow. The two fixtures exist to tell those apart.

**Therefore the fix is structural, not parametric — see §4.** Anchor on both ends and stop requiring
an unbroken chain through the middle; the middle can then be arbitrarily large without loosening the
boundary criterion at all. §4 is not an efficiency idea; it is the only route to nested and
massive-cargo elements.

---

## 3. Snap the boundary to its direct repeat

**relocate has no DR/TIR logic at all** — grep finds only prose. But a Starship junction is *defined*
by its direct repeat, and DR/TIR annotation is a large part of why `insert` + `flank` reaches 5-6 bp
while a co-linearity walk reaches kilobases.

`starfish flank` already exists as a dedicated DR/TIR annotator. Chain `relocate -> flank` so a
called boundary snaps to the DR within the refined bracket.

**Ground truth is already in hand:** `Integration/starbase_bench/starbase_truth_gold.tsv` carries
**434 rows with an `upDR`** and 194 with a TIR, from the curated+manual arm — independent of both
relocate and insert. Score DR recovery directly against them.

This is the step most likely to move the distal edge from kilobases to base pairs, because it
replaces "where did alignment stop" with "where is the repeat that defines the junction".

---

## 4. Ends-anchored matching (and the throughput case for cut-outs)

`starship-scan.py` — the minimap2 tool behind 2,466 of starbase's entries — already implements the
ends-anchored design: it keeps only alignments falling in the **first or last 5 kb of the query**,
pairs a first-flank hit with a last-flank hit on the same target in the same orientation, and lets
the gap between them float up to the query length. The ends anchor; the middle is unconstrained.

That is exactly the property §2 needs, and it independently corroborates the collaborator's
observation that the terminal ~1 kb co-evolves more than the interior.

**Do NOT adopt its architecture wholesale.** It takes a *known element sequence* as query and finds
where it occurs — presupposing the boundary relocate measures — and it has no CLASSIFY-beyond-the-
break step, which is relocate's entire contribution to the movement question.

### 4a. What ends-anchoring means for a WALK — replace the gap LIMIT with a RESUMPTION TEST

relocate cannot literally use starship-scan's ends, because it does not know the element's extent
in advance — that extent is the measurement. The transferable idea is subtler and it is what makes
§2's ceiling disappear.

Today `Walk_side` calls a run co-linear when consecutive chunks land "on that contig, in consistent
order, in one orientation, with target gaps no larger than --maxjump". **The gap size is the only
thing standing between a legitimate cargo crossing and a leap into unrelated sequence** — which is
precisely why one number cannot serve both (§2).

**Replace it with a test on the GEOMETRY of what resumes.** An element at source `S..S+L` sitting at
target `T..T+L` has a constant offset `T-S`; chunk *i* lands at `T + i*C`. Then:

- **crossing internal cargo** — the chunks inside the divergent block fail to align, and the run
  RESUMES on a consistent diagonal: same contig, same orientation, monotonic order, regular spacing.
  If the cargo is an indel the offset *shifts* by its length, so the resumed diagonal is **parallel**
  to the first, not identical. Slope preserved, intercept moved.
- **leaping a genuine boundary** — nothing consistent resumes. Later chunks land scattered, in mixed
  orientation, or not at all, because they are matching unrelated sequence or a paralogue.

So the discriminator is *"does a run of >= --resume-anchor chunks resume on a parallel diagonal?"*,
and **that question is independent of how large the gap was.** A 268 kb nested Starship and a 20 kb
cargo swap are the same case; only the offset shift differs. This is the property the tolerance dial
can never have.

    --resume-anchor  INT   consecutive chunks required to accept a resumed run (default: --minanchor)
    --maxgapbp             becomes a SOFT prior, not a wall: gaps beyond it are allowed when a
                           resumption passes, and recorded, so the old behaviour is recoverable
                           by setting --resume-anchor absurdly high.

**Emit the offset shift.** It is the length difference between the two copies across that gap — i.e.
the size of the cargo one carries and the other does not. relocate cannot currently measure this at
all, and it is the quantity the nested cases are actually about. New stats columns: `nResumes`,
`resumeShiftBp` (signed, summed), `maxResumeGapBp`.

**Four edge cases, all of which must be guarded or the resumption test becomes a licence to wander:**

1. **Tandem/repeat arrays** resume on a perfectly plausible diagonal that belongs to the *next repeat
   unit*, not the same element. Require the resumed run to be `>= --resume-anchor` AND reject when
   the offset shift is an integer multiple of a detected repeat period.
2. **Paralogous elements** elsewhere on the contig give a clean parallel diagonal. The existing hop
   guards (same genome, one landing place, `--maxhopplaces`) apply here too and must be reused rather
   than re-derived.
3. **Runaway** — the total span must still be bounded by `--length`'s maximum, and `OVERLONG` must
   still fire. Removing the gap wall must not remove the span ceiling.
4. **A resumption that never ends** — cap `nResumes` per side, so an element cannot be assembled out
   of an unlimited number of small parallel fragments, which is what a repeat-rich genome looks like.

**Validation is already in hand and is a genuine two-sided test**, because starbase states the answer:
`verdah1` (22,868 bp nested, currently crossable) must not change, and `aspluc6` (268,560 and
53,468 bp nested, currently uncrossable) must go from a truncated element to one whose span matches
the curated extent. If aspluc6 changes and verdah1 does not, the mechanism works. Nothing about that
test depends on the tolerance sweep.

**Hybrid aligner split** — assign each aligner to the step where its failure is cheapest:

| step | aligner | why |
|---|---|---|
| WALK (co-linearity to 800 kb) | **minimap2** | long-range structure; the throughput bottleneck. Borrow `--end-bonus 100` |
| CLASSIFY (sequence *beyond* the break) | **blastn** | sensitivity-critical: a missed diverged homolog reads as "no homology" and manufactures a FALSE JUMP |
| VERIFY | nucmer (unchanged) | `--intcov` / `--minintcov 0.5` |

Rules: record **which aligner produced each call** in the output row; never mix aligners within one
comparison; validate by *measuring* minimap2/blastn disagreement on the gold set rather than assuming
it. And recalibrate — `--pid 90`, `--maxjump`, `--maxgapbp` are tuned to blastn semantics, and
minimap2's presets encode divergence differently (asm5 ~0.1%, asm10 ~1%, asm20 ~5%).

---

## 5. Throughput: the blastn hit explosion

**Suspected cause of the 8 stalled production jobs.** The default is
`-task dc-megablast -evalue 0.0001 -max_target_seqs 1000000`, with **no culling limit and no repeat
handling**, inherited from `insert` — which issues far fewer queries because it does not tile.

The stalled genera are not the ones with the most comparisons; they are the ones with the biggest,
most repeat-rich genomes:

| genus | mean genome | comparisons | status |
|---|---|---|---|
| Cenococcum | **180 Mb** | 600 | stalled 1d+ |
| Tuber | **153 Mb** | 1,017 | stalled |
| Blastomyces | 56 Mb | 3,770 | stalled, 9.7 GB RSS |
| Talaromyces | 34 Mb | 3,536 | finished |
| Neurospora | 40 Mb | 975 | finished |

Blastomyces has *more* comparisons than Talaromyces and stalls anyway. Every 5 kb chunk hits
thousands of repeat copies and `max_target_seqs 1000000` retains all of them.

**Do not simply cap `max_target_seqs`, and do not reach for `-culling_limit`.** Culling deletes a hit
whose query range is enveloped by higher-scoring hits — and a relocated copy of a repeat-rich element
is exactly such a hit. That would suppress the signal relocate exists to find. **This one needs a
measured experiment, not a guessed parameter:** take one Cenococcum captain's chunk set, run it at
several settings, and record hits returned, wall time, peak RSS, and whether the known call survives.
Query-side repeat masking is the likelier safe lever, because it reduces what is *asked* rather than
what is *returned*.

---

## 6. Dynamic settings — what should adapt, and the four ways it goes wrong

Every tolerance above is a fixed constant applied to a corpus spanning **30-180 Mb genomes** and
**sub-15 kb to 1.36 Mb elements**. One constant cannot fit that range: `--maxgapbp 30000` is ~90% of
a median 33,764 bp element and ~5% of a 550 kb one. The same number means two different things.

### What should adapt, and to what

| parameter | key it to | rationale |
|---|---|---|
| `maxgapbp` (cargo tolerance) | **co-linear span already established** | after 200 kb of verified co-linearity a 60 kb gap is plausibly internal cargo; after 10 kb it is probably the end |
| `chunk` / `edgechunk` | **expected element size** | a tile must be far smaller than the thing it resolves |
| `maxElementLength` | observed size distribution | fixed at 800 kb; we have elements to **1.36 Mb**, which are silently unreachable |
| `pid` | **taxonomic distance of the pair** | 90 is unmeetable across genera (the production script says so) and needlessly strict within species |
| `max_target_seqs` | target repeat content | see §5 |

The `maxgapbp` rule is the valuable one: **tolerance proportional to evidence already accumulated**,
not a global constant. The walk knows how far it has got; that is the natural scaling variable.

### EDGE CASES — these are the reason to design it rather than just add flags

**(a) Runaway feedback — the dangerous one.** If tolerance grows with traversed span, a single false
extension raises the tolerance, which permits a larger false extension. That is positive feedback and
it can walk to the end of the contig. Guards, all three: cap at an absolute ceiling; grow on
**verified** co-linear span only (chunks that actually aligned, never chunks skipped as gaps); and
make growth sub-linear (e.g. `maxgapbp = min(cap, base + k*sqrt(span))`) so it cannot outrun evidence.

**(b) Small elements — a coarse chunk destroys exactly what relocate uniquely contributes.** Elements
under 15 kb are **29% of our corpus and come ONLY from relocate** (insert hard-filters at 15 kb). A
10 kb tile on an 8 kb element is larger than the element: nothing can be localised and the walk may
never register a co-linear step. So `chunk` needs a hard relation to expected element size
(chunk <= ~1/5 of it), which means starting coarse and *shrinking* on short elements, not one global
value.
> **The bench CANNOT detect this failure.** The starbase curated+manual arm has a hard floor at
> **14,993 bp and contains zero elements under 10 kb** — `SELECT evidence, MIN(elementLength), SUM(elementLength<10000)
> FROM joined_ships JOIN starship_features GROUP BY evidence` gives manual min 14,993 / 0 under 10 kb,
> starfish min 3,788 / 4 under 10 kb, so 4 of 3,843 corpus-wide. A coarse-chunk
> regression on small elements would pass the gold set silently. Test small elements separately,
> against our own relocate-derived sub-15 kb calls, or the validation is blind where it matters most.

**(c) Nested elements can capture the walk.** A contained element may itself be co-linear with a
*different* locus, so the walk can follow the wrong element out of the container. `aspluc12_s01820`
(contains s01818, which contains s01819) is a live three-deep case in the bench. A dynamic tolerance
large enough to cross the 268 kb nested block is also large enough to walk into it and keep going.
Tolerance and nesting interact; test them together, never separately.

**(d) Determinism and per-row provenance.** If parameters adapt per element, two output rows were
produced under **different settings**, and comparing them is the straddle problem re-created at row
level. Two hard requirements: adaptation must be a pure function of the data (never of run order,
job chunking, or corpus composition, or the same element gives different answers in different runs);
and **every realised parameter must be written into the output row**, not just the invocation
defaults. `relocate.stats` already carries `refinedL`/`refinedR` per row for exactly this reason —
extend that habit to `chunkUsed`, `maxgapbpUsed`, `pidUsed`.

**(e) Contig edges stay censored.** No amount of adaptive growth converts an unsearchable comparison
into evidence. `ABSENT_EDGE` is 783 captains (18.7%) and must remain "not tested", never a negative.

**(f) Interaction.** Each dial adapting independently can compound — bigger chunk *and* lower pid
*and* higher tolerance is a walk with no brakes. Change one at a time, against the same gold set,
and keep the others pinned. This is §0's rule applied to the adaptive versions.

### Ship it as opt-in

Default to today's fixed values so existing results stay reproducible; put adaptation behind explicit
flags (`--adaptive-gap`, `--auto-chunk`) with the realised values recorded per row. A parameter that
silently changes behaviour between versions is how a corpus becomes uncomparable with itself.

---

## Sequence, and what each step is measured against

**REORDERED 2026-08-14** once §2's ceiling was proven. Raising the cargo tolerance was going to be
step 4; it is now struck entirely, because no value of it works. The resumption test (§4a) takes its
place and moves up.

1. **§0 decouple tolerances from chunk** — DONE. Prerequisite; nothing else is readable without it.
2. **§4a resumption test (ends-anchored)** — the only route to nested and massive-cargo elements.
   Two-sided acceptance test needing no sweep and no truth-liftover: `aspluc6` must change,
   `verdah1` must not.
3. **§5 blastn throughput** — measured experiment on Cenococcum; the four killed genera are the
   acceptance test. Independent of everything above.
4. **§1 variable-resolution tiling** — per-edge error; expect the distal floor to fall with
   `--edgechunk`, since it is a resolution limit, not a biological one.
5. **§3 DR snapping** — score against the 434 `upDR` rows; the step most likely to take the distal
   edge from kilobases to base pairs.
6. **§4 hybrid aligner** — last, because it changes the calibration everything above was tuned on.

~~**§2 raise the cargo tolerance**~~ — **STRUCK.** Proven impossible by the table in §2 (starbase
`starship_features`: 9,254 element lengths against the 44 `containNested` blocks) — crossing the
median nested block of 98,360 bp requires a tolerance that leaps 84.0% of all elements whole. Keep
the sweep (§7) as a diagnostic that distinguishes *has an elbow* from *has none*, not as a way to
pick a bigger number.

**Before step 2 can run at all:** fix the starbase join (§2's red block). Steps 2-4 all score against
the gold set, and every ome-based join to it compares different organisms. Step 5 (blastn) and the
lever-1 check below are unaffected — both are internal measurements that never reference starbase.

**Already implemented (2026-08-13, local, uncommitted):** refinement was gated on
`$elementCall eq 'DIFFERENT_SITE'`, an exact match that excluded `DIFFERENT_SITE_WEAK` and
`ONE_SIDED` — 16,732 of 21,688 boundary-evidenced rows (77%) received no base-resolution refinement
at all. Widened to the three names `build_boundary_elements.py` counts as BOUNDARY_CALLS.

**CONFIRMED on real data** (bench cluster 9653880, six genera complete): `DIFFERENT_SITE_WEAK` now
shows **3 of 6 eligible L edges and 6 of 12 eligible R edges refined (~50% of eligible)**, against
**0 of 14,991 rows** under the old gate in production. Slightly below `DIFFERENT_SITE`'s 64% of
eligible, which is the expected direction for weaker evidence. `ONE_SIDED` has not appeared in a
completed genus yet, so that half is still untested. Note this confirms refinement **fires**, not
that it is **more accurate** — accuracy needs the gold set, hence the join fix above.

**Score per edge, never pooled**, and report detection/recall separately from edge error. Table S1
scores `beginDiff` and `endDiff` separately for the same reason.
