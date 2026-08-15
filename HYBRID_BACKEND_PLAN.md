# Hybrid minimap2/blastn backend for `main/relocate` — implementation plan

Status: **plan only. Nothing here is implemented, and the plan's own conclusion is that the swap is
not shippable on any evidence collected so far.** Written 2026-08-14 against `main/relocate`
(2,874 lines), minimap2 2.30-r1287, blastn 2.16.0+.

This document supersedes the aligner-split table in `RELOCATE_IMPROVEMENTS.md` §4 as a *safety*
argument (§1.3 below shows why that split does not protect what it claims to protect). It does not
supersede it as a *scope* statement: only one of the four aligner call sites is a candidate at all.

---

## 0. What four independent probes agreed on, and where they disagreed

Four probes attacked this question separately. Their agreements are the load-bearing part of this
plan; their disagreements are resolved explicitly below rather than averaged.

**Unanimous:**

1. The measurement that motivated the swap cannot see its own loss. `SESSION_2026-08-14_RELOCATE.md`
   §D reports `blastn 26,511 hits / 791 chunks with a hit` vs `minimap2 791 hits / 791 chunks with a
   hit → shared 791, blastn-only 0, nothing lost`. The statistic is **chunks with ≥1 hit**, which is
   saturated at 791/791 by construction, and it was run under `--secondary=no` — one alignment per
   chunk, against a blastn mean of 33.5 HSPs per chunk. Every loss mode reproduced by all four
   probes leaves the chunk with ≥1 hit. Probe 3 showed the *pair*-level metric
   (`(chunk, contig)` recovery, ~100%) is saturated too, while 6.78% of the diagonals the walk
   actually indexes were gone.
2. `--secondary=no` is catastrophic and must never be used: it destroyed 65.5% of the
   presence/PRESENCE anchor gate (113 → 39 `(captain, target-genome)` units, probe 3).
3. `-p` / `-N` tuning is insufficient; only `-P` restores the hit set (8/8 vs 3–4/8 on an 8-copy
   repeat family, probe 2; the 4-locus fixture where only `-P` worked, probe 1).
4. `-c` is mandatory — without base-level CIGARs, cols 10/11 are chain estimates (measured 39.9% on
   a genuinely 92.26% alignment) and `cg:Z` does not exist, which makes the segment split below
   impossible.
5. asm5 is arithmetically disqualified (§2).
6. PAF cols 4 and 8 are 0-based; the resulting off-by-one is **one-sided** and lands inside the
   existing instruments' noise floor.
7. Strand lives in PAF col 5, not in coordinate order; re-deriving it from `sstart <= send` labels
   every alignment `+`.

**Disagreements, resolved:**

| question | probe positions | decision | reason |
|---|---|---|---|
| `--no-long-join` | P2: required, restores BLAST's HSP split at G=2000–8000. P1/P3/P4: silent. | **No.** | The CIGAR segment split (§3.4) subsumes it and closes the residual 540–1500 bp band `--no-long-join` leaves open (P2 measured G=500 → 88.4%, G=1000 → 81.0%, both still deleted). Its cost on genuine long-range co-linearity is unmeasured, and long-range co-linearity is the *only* thing minimap2 was proposed for. Do not pay an unmeasured cost for a property we get for free. |
| `-f 0` | P2: changed nothing on its fixtures. P3: used it throughout. | **Yes.** | P2's fixtures were maximum-entropy random sequence, the case where the repetitive-minimizer filter never fires. relocate's hop guards are *rejection counters that read hit counts*; a seed filter that drops high-occurrence minimizers deletes precisely the hits those counters need, and it deletes more of them the more repetitive the genome — i.e. exactly on the stalled genera. Cost is throughput, which is measurable; risk is silent, and scales the wrong way. |
| bitscore proxy | P1: "one site, a sort, AS:i is safe." P2/P3: it is a tiebreak whose winner supplies the emitted target coordinates in the normal case. | **Retire the field; do not proxy it.** | P2/P3 are right on the code (§4.1). Rather than argue about `AS:i` vs `s1:i`, remove bitscore from the tuple contract and put a backend-independent quantity in its place, **in the blastn arm first** (Stage 0), where the change is provable as a no-op. |
| success metric | P1: HSP sets. P2: HSP sets + first-element order. P3: HSP sets + call diff. P4: end-to-end call diff. | **All of them, layered (§5).** | P4 is the only probe that ran relocate end to end, and it found a failure (`RELOCATED 11 → 0`) whose mechanism no hit-set metric predicts (§1.3). Hit-set diffing is necessary and not sufficient. |

**The one end-to-end measurement anybody has.** Probe 4, four-arm A/B on `proto/mini` (38 captains,
3 *A. oryzae* genomes, identical inputs, exit 0 in every arm):

| arm | RELOCATED |
|---|---|
| blastn (current default) | **11** |
| `minimap2 -cx asm20` naive drop-in | **0** |
| `minimap2 -cx asm20 -N 50 -p 0.05 --secondary=yes` | **9** |

The tuned arm still loses 2 of 11 and the table looks clean in all three cases. Any plan that does
not explain and close that gap is not a plan.

---

## 1. THE DECISION: where the split goes

### 1.1 The four aligner call sites

| # | site | line | tool today | query scale | what its sensitivity decides |
|---|---|---|---|---|---|
| A | `Blast_chunks` (WALK) | 758 | `blastn -task dc-megablast -evalue 0.0001 -max_target_seqs 1000000 -perc_identity <pid>` | whole corpus, tiled at `--chunk 5000`, up to 149 Mb of query per round | **a CALL, in both directions** |
| B | `Flank_homology` (CLASSIFY) | 1961 | `blastn -task dc-megablast -evalue 1e-5 -perc_identity <flankpid=70>` | one 20 kb × 40 kb pair per side per call | **a CALL, in the dangerous direction** |
| C | `Refine_boundary` | 2076 | `blastn -task megablast -perc_identity <pid>` | one 30 kb × 30 kb pair per side per call | a NUMBER (`refinedL`/`refinedR`) — but one consumers read as the answer |
| D | `Interior_coverage` | 2018–2022 | `nucmer` / `delta-filter` / `show-coords` | one region pair per call | a NUMBER (`intCov`) and a QC gate |

### 1.2 The decision

> **Site A only, behind an opt-in `--backend minimap2` that never becomes the default in this plan.
> Sites B, C and D stay on blastn/nucmer, permanently, for reasons that are not about throughput.**

Stated in the terms the question asks for:

- **Where sensitivity decides a call, do not change the aligner without proving equivalence.**
  Site A is the only throughput bottleneck (it is the only site whose query volume scales with the
  corpus; B/C/D are per-call and bounded by `--flankwin 20000` and `--refinewin 15000`). It is also
  the site where a lost alignment does the most damage, because relocate does not read a missing
  hit as missing data — `Walk_side` reads it as *homology ran out* (`$gapRun++` → `$broke = 1`,
  line 1598), which is a **positive** `DIFFERENT_SITE` call with a boundary drawn too close to the
  captain. Losing hits here manufactures calls; it does not merely drop them. And it manufactures
  them in the second direction too: `nPlaces` (line 1467, `next if > --maxhopplaces 3`) and
  `rivals` (lines 1499–1511, `next if > 0`) are **rejection counters implemented by counting hits**,
  so a truncated hit list makes a repeat look unique and licenses a hop the guard exists to refuse.
  Probe 2 measured the flip at exactly the default: blastn 8 places → hop rejected; `-cx asm20`
  3 places → hop accepted. Line 1697's `if ($cont >= 2 && $out{'nHops'} == 0)` then means the fired
  hop *also* disables the `assembly_join` route to UNSCORABLE. Fewer hits, more calls, both wrong.
  So site A is a candidate only under proof, never under benchmark.

- **Where sensitivity decides a call in the direction of a false positive, do not change it at all.**
  Site B is disqualified outright and not by throughput. `--flankpid` defaults to **70**, and
  `Opts_check` actively *lowers* it if it ever reaches `--pid`, with the comment that a flank test
  run at or above `--pid` "could not see the very drift it exists to catch." asm20's scoring matrix
  (`-A1 -B4`) has a breakeven identity of B/(A+B) = **80%**. Probe 3 measured the cliff on 20 kb
  synthetic flanks: at 82% asm20 returns 19,854 aligned bp; at 80%, 18,715 bp; at **78%, zero**;
  blastn returns ~20,000 bp throughout. `$aln = 0` fails the `>= --minflankaln 1000` gate at line
  1016 and the side becomes `DIFFERENT_SITE` / `FLANK_ABSENT` — **a false relocation**, which is
  precisely the failure `Flank_homology` was written to prevent ("15% flank substitution, same
  locus, no jump — reported as DIFFERENT_SITE"). The entire 70–80% band the flag exists to cover is
  structurally invisible to asm20. `map-ont` holds ~20,000 bp down to 75% (probe 3), but adopting a
  second preset for one sub means two different `--pid` semantics inside one run; refuse.

- **Where sensitivity only decides a number, change it only if the number is not the deliverable —
  and here it is.** Site C looks safe on the "only a number" test and is not, for a specific code
  reason: `Refine_boundary` selects the winning HSP by **length** (line 2087,
  `if (not defined $bestLen or $len > $bestLen)`) while its own comment says it wants "the HSP that
  reaches furthest toward the ELEMENT side of the window." Under blastn on a 30 kb window those
  coincide. Under a chained aligner, `blen` counts deletions, so a chained block wins the
  longest-HSP test with endpoints at the window edges and places `refinedL`/`refinedR` up to
  `--refinewin` = **15,000 bp** from the truth. Those two columns are what downstream consumers treat
  as the base-resolution answer. There is no throughput case for changing site C (one 30 kb pair per
  side per call) and a 15 kb error case against it. Site D is nucmer, is the *independent* check by
  design, and swapping it would make the verification share machinery with the thing it verifies.

### 1.3 Why "keep CLASSIFY on blastn" does **not** make the walk swap safe

`RELOCATE_IMPROVEMENTS.md` §4 assigns WALK→minimap2 and CLASSIFY→blastn "so a missed diverged
homolog cannot manufacture a false jump." **That protection does not exist**, and probe 4 both
measured it and named the mechanism; it is verifiable in the code:

`Flank_homology` does not take a hit list. It takes a **window position**, and every input defining
that position comes out of `Walk_side`:

```
line  990-996  my $edge = ($side eq 'L') ? $srcLeft : $srcRight;
               Flank_homology($sSeq, $edge, $side, $tSeq, $tgtLo, $tgtHi, $opts->{'flankwin'}, ...)
line  909-911  $srcLeft  = $measL ? $res{'L'}->{'srcEdge'} : $capBegin;
               $srcRight = $measR ? $res{'R'}->{'srcEdge'} : $capEnd;
line 1614-1616 $out{'srcEdge'} = ($side eq 'L') ? $cBegin + $qs - 1 : $cBegin + $qe - 1;
               $out{'tgtEdge'} = ...
line 1930      my ($sLo,$sHi) = ($side eq 'L') ? ($srcEdge-$win, $srcEdge-1) : ($srcEdge+1, $srcEdge+$win);
```

Fewer hits → a shorter walk → `srcEdge` sits **inside the element** → the ±20 kb flank window is cut
from element sequence rather than flank sequence. blastn then runs, correctly, on the wrong
sequence. The arm that was supposed to be the safety net returns a confident answer to a question
nobody asked. This is why probe 4's naive arm produced a *complete, plausible, exit-0* table with
`RELOCATED = 0`.

**Consequence for this plan:** the split is a scope statement, not a safety guarantee. Site A must
be proven equivalent on its own; nothing downstream will catch its errors.

---

## 2. THE EXACT FLAG SET

```
minimap2 -c -x asm20 -P -f 0 --end-bonus 100 \
         -t <--threads> -I 8G --split-prefix <outdir>/<prefix>.r<round>.mmsplit \
         -o <outdir>/<prefix>.r<round>.chunks.paf \
         <--mmdb target.fna|target.mmi> <outdir>/<prefix>.r<round>.chunks.fna
```

then

```
aux/paf2blast6.pl --pid <--pid> --gapsplit 100 --trimwin 200 \
    < <prefix>.r<round>.chunks.paf > <prefix>.r<round>.chunks.blastn
```

Note the argument order: minimap2 takes **target first, query second**, the opposite of blastn.

### 2.1 New required input

`--database` is a **BLAST database prefix** (line 758, `blastn -db`). minimap2 cannot read it. The
backend therefore requires a new `--mmdb <path>` pointing at the concatenated target FASTA or a
prebuilt `.mmi`. `Opts_check` must refuse `--backend minimap2` without `--mmdb`, in the same style as
the existing `--database` check. Both arms must be built from the *same* FASTA set or the
equivalence test is comparing two corpora.

### 2.2 Preset: asm20, and why asm5 is arithmetically impossible

Verified against the installed binary (`minimap2 2.30-r1287 --help`):

| preset | -A | -B | -k/-w | positive-score breakeven identity = B/(A+B) |
|---|---|---|---|---|
| asm5 | 1 | 19 | 19/19 | **95.0%** |
| asm10 | 1 | 9 | 19/19 | **90.0%** |
| asm20 | 1 | 4 | 19/10 | **80.0%** |
| map-ont | 2 | 4 | 15/10 | 66.7% |

An alignment of length L at identity p scores `L(p·A − (1−p)·B)`, which is ≤ 0 below B/(A+B). So:

- **asm5 cannot return a positive-scoring alignment below 95% identity.** relocate's `--pid` default
  is **90**. asm5 is therefore incapable, as arithmetic and not as tuning, of returning the copies
  relocate is asked to find. This is not a hypothetical: the same defect was already measured on
  this project's starbase liftover, same data, same tool, one flag — **asm5 gave 11 placements where
  asm20 gave 2,435** (commit `efed2a6`). Treat "the preset was wrong" as the prior whenever a
  minimap2 arm returns a suspiciously clean null.
- **asm10's breakeven is 90.0%, exactly on `--pid`.** Copies at 90–92% score near zero and fall
  under the preset's `-s 200` chaining floor. No headroom.
- **asm20's breakeven is 80%, giving 10 points of headroom below `--pid 90`.** This is the only asm
  preset with any margin at relocate's operating point.

**Guard rail, mirroring the existing megablast→dc-megablast auto-switch at `Opts_check`:** if
`--backend minimap2` and `--pid < 82`, refuse the run with a printed explanation and the arithmetic,
rather than silently returning "no copies exist." (82 = 80% breakeven + 2 points, so an alignment at
`--pid` still scores positively over a full chunk.)

### 2.3 Each flag, justified

| flag | why | what breaks without it |
|---|---|---|
| `-c` | base-level alignment; emits `cg:Z`, and makes cols 10/11 real rather than chain estimates | the segment split (§3.4) is impossible; identity is wrong by ~50 points; boundaries move by tens of bases |
| `-x asm20` | §2.2 | asm5/asm10 cannot see the 90–95% band that `--pid 90` exists to admit |
| `-P` | retain all chained alignments; do not prune | measured 3–4 of 8 repeat-family loci vs 8/8; `nPlaces`/`rivals` collapse and the hop guards invert; on one contig, `-p 0.8` against a 99% primary suppresses every secondary below 95.2%, i.e. the whole 90–95% band |
| `-f 0` | disable the repetitive-minimizer filter | the guards read hit counts; a seed filter that discards high-occurrence minimizers deletes them, worst on the repeat-rich genomes this change targets |
| `--end-bonus 100` | reward reaching the query end | minimap2 clips ends where blastn's X-drop extends to them; measured on a 300 bp anchor, `alen` 280 vs blastn 300 — under the `--anchorhsp 300` floor. A lost anchor deletes an entire `(captain, target contig)` comparison via the presence/PRESENCE precondition at line 868, and the output states it as biology |
| `-I 8G --split-prefix` | force multi-part index results to be merged correctly, and make the part count auditable | probe 1 measured the retained hit set changing with `-I` alone (51 / 148 / 200 alignments at 4G / 1M / 200K). At ~40 Mb per fungal genome a 100+ genome target crosses 8G, and where the split falls depends on genome order — the hit set stops being a function of the inputs alone |
| `-t` | threads | — |

### 2.4 Flags that are forbidden

- `--secondary=no` — destroys 65.5% of the anchor gate.
- Any `-p` / `-N` tuning in place of `-P`.
- `-a` / SAM output. A reverse-strand partial match gives PAF `qs=0 qe=3000` but SAM `FLAG=16
  CIGAR=2000S3000M` — the read is stored reverse-complemented, so CIGAR-derived query coordinates
  are 2000..5000 instead of 0..3000. Line 1615 has no query-side normalisation (unlike the subject
  side at 815–816), so `srcEdge` lands at the wrong end of the chunk, off by up to a full `--chunk`
  (5 kb), silently, on reverse-strand matches only.
- Any filter on `tp:A:` or `mapq`. Under `-P` **every** row is `tp:A:S` with `mapq 0`; without `-P`,
  `tp:A:I` rows are inversions and filtering deletes them.

---

## 3. THE FIELD MAPPING

### 3.1 Design rule: the converter emits `outfmt 6`, not a new format

`Blast_chunks` parses ten named fields at line 778 with **no field-count check**, from a path that is
just a string. Feeding it a raw PAF assigns `$pident = qstart`, `$length = qend`,
`$qstart = strand`, `$sstart = target LENGTH`, `$send = target START`; line 816 then compares contig
length to contig start and returns `'-'` for essentially every row, and `$length ≈ 5000` sails past
`--hsp 1000`. Perl warns once about a non-numeric strand and otherwise runs to completion, producing
a full, plausible, entirely wrong call table.

So: **`aux/paf2blast6.pl` writes a genuine 10-column outfmt-6 file to the existing
`<prefix>.r<round>.chunks.blastn` path.** Lines 776–818 of `main/relocate` are then unchanged, the
normalisation at 815–816 keeps working, and — critically for §5 — the two arms produce
**byte-comparable hit files**. The raw PAF is kept alongside as `.chunks.paf` for audit.

### 3.2 The table

PAF columns: 1 `qname` · 2 `qlen` · 3 `qstart` (0-based, inclusive) · 4 `qend` (0-based, exclusive)
· 5 `strand` · 6 `tname` · 7 `tlen` · 8 `tstart` (0-based, inclusive) · 9 `tend` (0-based, exclusive)
· 10 `nmatch` · 11 `blen` · 12 `mapq` · tags `cg:Z`, `NM:i`, `AS:i`, `de:f`, `tp:A`, `s1:i`.

All derivations below are **per emitted segment** after the CIGAR split of §3.4. Let a segment span
query `[qs0, qe0)` and target `[ts0, te0)` in PAF coordinates, with `m` matched bases and `b`
alignment columns taken from its own CIGAR slice.

| # | outfmt6 field | PAF source | arithmetic | note |
|---|---|---|---|---|
| 1 | `qseqid` | col 1 | verbatim | PAF preserves `cap1\|R\|0` byte-for-byte — pipes intact, no suffix — so the `m/\|C\|0$/` anchor test at line 793 and the `$chunks->{$qseqid}` lookups at 796/811 work unchanged. Verified. |
| 2 | `sseqid` | col 6 | verbatim | preserves `tgtgenome_ctg1`, so the self-contig compare at 797 and the `--separator` split at 806 work. **Risk is on the BLAST side, not here:** a database built without `-parse_seqids` prefixes `lcl|`, which would make the two arms' `sseqid` disagree and break the §5 join. Build both arms from the same FASTA. |
| 3 | `pident` | cols 10, 11 | `100 * m / b` | **Never `100*(1 − de:f)`.** `de` is gap-compressed: on a `2500M3000D2500M` record it reports 0.0002 (99.98%) against `m/b` = 0.625. Across 55,964 rows probe 3 measured `(1−de) − (m/b)` at median +0.22 pp, p90 +8.01 pp, p99 +21.31 pp, max +69.96 pp; 7,869 alignments pass one filter and fail the other, a 9.2% swing in retained pairs from the metric choice alone. `aux/relocate-dendro.py` uses `de` legitimately (it wants a gap-compressed distance) — do not copy the idiom here. **Field [3] is read nowhere in the tuple, so nothing downstream re-imposes `--pid`; this line is the only enforcement point.** |
| 4 | `length` | col 11 (segment) | `b` | direct analogue of BLAST's `length` (alignment columns incl. gap columns). After the §3.4 split, `|target span − query span| ≤ --gapsplit` by construction, so field [5] and the `[sLo,sHi]` span describe the same quantity — which is what the `0.8*chunk` guard at 1439 and the four `0.5*chunk` guards at 1452 / 1481 / 1505 / 1683 require, and what a merged record breaks (an 8,001 bp subject span for a 5,000 bp query). |
| 5 | `qstart` | col 3 | **`qs0 + 1`** | PAF is 0-based inclusive; BLAST is 1-based inclusive. |
| 6 | `qend` | col 4 | **`qe0`** (unchanged) | PAF's 0-based *exclusive* end equals the 1-based *inclusive* end. Measured: blastn `qstart=1 qend=5000`, PAF `qs=0 qe=5000`. **The error is one-sided: starts are one low, ends agree.** |
| 7,8 | `sstart`, `send` | cols 5, 8, 9 | `sLo = ts0 + 1`, `sHi = te0`; then emit `strand == '+' ? (sLo, sHi) : (sHi, sLo)` | PAF keeps target coordinates **ascending on both strands** and puts orientation in col 5; blastn encodes minus by reversing `sstart`/`send` (49,919 of 102,058 rows in probe 3's fixture). Emitting in BLAST convention means line 816's `($sstart <= $send) ? '+' : '-'` re-derives the correct strand and stays correct. **Never plug `ts/te` into the `sstart/send` slots directly** — that yields `'+'` for 100% of rows, which makes `next if ($cStrand ne $prevStrand)` at 1584, the strand equality tests at 1482 / 1786, and the `tgtEdge` end-selection at 1616 all inert, and the walk crosses between opposite-orientation loci producing long, clean-looking co-linear runs. |
| 9 | `evalue` | — | emit `NA` | §4.2 |
| 10 | `bitscore` | — | emit `m` (matched bases) | §4.1 |

### 3.3 The off-by-one, written out, and where it lands

```
qstart_blast = qstart_paf + 1        sstart_blast = tstart_paf + 1
qend_blast   = qend_paf              send_blast   = tend_paf
invariant:   qend_paf - qstart_paf  ==  qend_blast - qstart_blast + 1
```

If the `+1` is skipped:

- line 1615, `$out{'srcEdge'} = ($side eq 'L') ? $cBegin + $qs - 1 : $cBegin + $qe - 1` — the **L side
  only** shifts 1 bp outward; the R side is exact. `$cBegin` is 1-based (line 726 does
  `substr(..., $begin - 1, ...)`).
- line 913, `my $sharedSpan = $srcRight - $srcLeft + 1` — grows by exactly 1 bp on **every call with a
  measured left boundary**. A one-directional inflation of the one number this module exists to
  produce.
- line 1616, `tgtEdge` — 1 bp low wherever it selects `$sLo` (i.e. `('+','L')` and `('-','R')`).
- lines 2089–2090, `Refine_boundary`'s `$bestQ = $sLo + $qEdge - 1` — same shape, if site C is ever
  converted (it is not, in this plan).

This must be caught by an **assertion in the converter**, not by a fixture. `aux/relocate-regress.sh`
already reads `edge_median_bp 1, edge_p90_bp 1` over 8 edges; `proto/compare_to_starbase.py` bins at
`--slop 2000`. A systematic +1 bp is the largest error this module's existing validation cannot
distinguish from its own noise floor — while the module's headline claim is boundary accuracy to
1 bp.

### 3.4 The CIGAR segment split — the part nobody proposed and the plan turns on

**The unit mismatch is the decisive hazard, ahead of `-N` and ahead of the field map.** relocate's
downstream logic reads BLAST **HSPs** (local maximal segments). minimap2 emits **chained records**
that bridge indels.

Measured (probe 2): a 5 kb chunk at ~97% identity over a target-side insertion of G bp.

| G | blastn | minimap2 `-c -P -x asm20` | `100*nmatch/blen` | fate under a naive `--pid 90` filter |
|---|---|---|---|---|
| 200 | 2 HSPs ~97% | 1 rec, `alen` 5200 | 93.42 | kept |
| 500 | 2 HSPs ~97% | 1 rec, `alen` 5500 | 88.40 | **DELETED** |
| 1000 | 2 HSPs ~97% | 1 rec, `alen` 6000 | 80.98 | **DELETED** |
| 3000 | 2 HSPs 96.70 / 96.55 | 1 rec, `alen` 7999, `cg:Z:2500M3000D2500M` | 60.40 | **DELETED** |
| 8000 | 2 HSPs ~97% | 1 rec, `alen` 13000 | 37.26 | **DELETED** |
| 12000+ | 2 HSPs ~97% | 2 recs 96.8 / 97.3 | — | kept |

Closed form: `pident = nmatch / (nmatch + G)`, so at `nmatch ≈ 4860` and `--pid 90`, **any bridged
indel larger than ~540 bp self-deletes.** And the deletion is not a dropped row — the chunk then has
*no* row, `Walk_side` takes the `not defined $cands` branch, `$gapRun` exceeds `--maxgapchunks`,
`$broke = 1`, and **a boundary is emitted**. A cargo indel becomes a fabricated synteny break, at
exactly the cargo the §4a resumption machinery exists to cross. `-g 500`, `-z 50`, `-z 50,50` and
`-r 500` all failed to split the G=3000 case: the merge happens in the DP extension under the
two-piece affine gap cost, not in chaining, so `-g` cannot reach it.

**The fix, and it is mandatory:**

```
for each PAF record:
    walk cg:Z left to right, maintaining (q_off, t_off, m, b) for the current segment
    on an I or D operation of length >= --gapsplit (default 100 bp):
        close the current segment, emit it, start a new one past the gap
    emit the final segment
for each emitted segment:
    trim from each end while the identity over a --trimwin (default 200 bp) sliding
      CIGAR window is < --pid            # see §7 R10
    drop the segment if  100*m/b < --pid
    drop the segment if  b < --hsp       (or < --anchorhsp when qseqid =~ /\|C\|0$/)
```

`--gapsplit 100` is stated **in base pairs and is not derived from `--chunk`**: `Opts_check`'s own
comment records that scaling a bp floor by a resolution knob "made `--chunk` untestable," and 100 bp
is well under the 540 bp self-deletion point at defaults while matching the 200 bp floor already used
twice in this file (lines 1969, 2085).

**Converter post-conditions, asserted, non-optional:**

1. `|(sHi − sLo + 1) − (qend − qstart + 1)| ≤ --gapsplit` for every emitted row.
2. `qend − qstart + 1 == qe0 − qs0` for every emitted row (the off-by-one check).
3. Round-tripping a `-` strand row through the emitted `(sstart, send)` and back through line 816's
   ternary reproduces col 5.
4. Segment count, gap-split count, and rows dropped by each floor are printed to STDERR and
   surfaced in the run log (§5, denominator (d)).

The mirror case is handled by the same code: a source-side deletion gives blastn `2001 + 2500` and
minimap2 `2000M500I2500M`.

---

## 4. FIELDS THAT CANNOT BE FAITHFULLY REPRODUCED

The tuple pushed at line 817 is
`[0]=sLo [1]=sHi [2]=sStrand [3]=pident [4]=bitscore [5]=length [6]=qstart [7]=qend`.

Confirmed by exhaustive grep of every array-index read in the file (hits at 878, 1341, 1392, 1451,
1561, 1583, 1602, 1787, 1844, 1869, 2038): **index 3 is read nowhere** in this tuple — 1392 is
`Find_resumption`'s `$gres->[3]` on a different tuple, 2038 is a nucmer field. **Index 4 is read at
exactly one site, line 878.**

### 4.1 `bitscore` — read at one site, and it is a threshold-adjacent tiebreak, not a cosmetic sort

```
line 878   my @capCands = sort {$b->[4] <=> $a->[4]} @{$hits->{$capChunk}->{$tContig}};
line 879-895   foreach my $cand (@capCands) { ... if (not defined $bestRun or $run > $bestRun) { $capHit = $cand } }
line 927-928   $tgtLo = $capHit->[0] if (not defined $tgtLo);
               $tgtHi = $capHit->[1] if (not defined $tgtHi);
```

The loop uses strict `>`, so **candidates tied on co-linear run length resolve to whichever the sort
put first**, and `$capHit` then supplies `tgtLo`/`tgtHi` — which the code's own comment at 918–925
calls "the NORMAL case, not an edge case: 12 of 18 relocation calls had exactly one target edge
undefined." Those coordinates are emitted (`tgtBegin`, `tgtEnd`) and are what `Interior_coverage`
and `Flank_homology` are handed.

`AS:i` is **not** a safe substitute. Probe 3 measured, on a 2,500 bp captain with a truncated
near-identical paralogue against a full-length diverged copy: blastn picks FULL in all six
configurations, `AS:i` picks TRUNC in three of six. `AS` also compresses the margin (blastn
3793 vs 3121 = 21% apart; AS 1708 vs 1660 = 2.8% apart), so exact and near ties — where PAF file
order decides — become far more common.

**Decision: retire the field rather than proxy it.** Put **matched bases** in index 4 in *both*
backends:

- blastn arm: `m = int(length * pident / 100 + 0.5)` from the existing outfmt-6 fields.
- minimap2 arm: `m` = segment `nmatch`.

Then line 878 becomes `sort {$b->[4] <=> $a->[4]}` over a quantity both aligners compute identically
wherever they agree on the alignment. This is a **Stage 0 change made in the blastn arm alone**
(§6), where its acceptance criterion is that the full call diff against the current build is
**empty** — which is the proof that it is a re-expression and not a behaviour change.

Additionally, because four sites read the *first element* of a per-`(chunk,contig)` array —

| line | read | what it decides |
|---|---|---|
| 1683 | `foreach my $h (@{...}) { if ($h->[5] >= 0.5*$chunkSize) {...} last; }` — the `last` is **unconditional**, so row 1 is the only row ever examined | `$cont` → `stopReason='assembly_join'` → UNSCORABLE |
| 1499–1511 | first qualifying row per rival contig (`last` inside) | GUARD 3 `$rivals` → hop accept/reject |
| 1776 | `my $h = $anyHit->{$c}->[0];` | `@elsewhereAt` → `Elsewhere_block` → `ewBlock >= --minelsewhere 3` → **DIFFERENT_SITE** |
| 1783–1789 | first **same-strand** row, not the nearest | `beyond++` vs `elsewhere++` → **SAME_SITE vs DIFFERENT_SITE** |

— and blastn happens to emit HSPs best-first within a subject (probe 3: 2,563 of 2,563 pairs in
descending bitscore order) while PAF order is chain order (**221 of 2,437 multi-alignment pairs out of
`AS:i` order, 9.1%**), the ingest must **sort each candidate array descending by matched bases**
before it reaches the walk. Also a Stage 0 change, also validated as a no-op under blastn. The module
has already been hardened twice for exactly this class of bug on *contig* iteration (the "SORTED,
because this loop picks ONE contig and then lasts" comments at 1683 and 1774); the *array* order was
left inherited from the aligner and is safe only by accident.

### 4.2 `evalue` — parsed and discarded, but a live **search** filter

`$evalue` is split at line 778 and never stored, so the *field* costs nothing. But line 2838 sets

```
$opts->{'blastopts'} = '-task dc-megablast -evalue 0.0001 -max_target_seqs 1000000'
```

and `-evalue 0.0001` is a **search-time filter with no minimap2 equivalent**. The minimap2 arm
therefore has no significance floor, and probe 1 measured the consequence directly: an 880 bp query
at 85.1% identity is returned by `-cx asm20` and rejected by `blastn -perc_identity 90`. Direction is
hits **gained**, which is not free — extra rows inflate `$nPlaces` and `$rivals` and can reject
legitimate hops.

**No proxy. Emit `NA` in column 9 and argue the floor is redundant, with the arithmetic:** the
converter already enforces `--pid 90` per segment and `--hsp 1000` / `--anchorhsp 300` on length. At
asm20 (`A=1, B=4`) a 1,000 bp segment at 90% identity scores `1000(0.9 − 0.4) = 500`, far above the
preset's `-s 200` chaining floor, and a 300 bp anchor at 92% scores `300(0.92 − 0.32) = 180` —
*below* it, which is why probe 2 found the 300 bp / 90% case lost entirely and recoverable only with
`-m 20 -s 40 -n 2`. **Therefore: do not lower `-s`** (it admits junk everywhere to fix one cell), and
instead report the anchor pass rate per backend as a first-class denominator (§5, (c)) so the loss is
visible rather than argued.

The one thing `-max_target_seqs 1000000` proves is worth carrying forward: the authors already had to
defeat BLAST's own 500-target default because these counts are **rejection counters**. minimap2's
equivalent default is `-N 50`, 20,000× smaller, and unlike BLAST **there is no value of `-N` that
works** — probe 2 measured 4/8 at `-N 1000`. That is the whole case for `-P`.

### 4.3 Summary

| field | reproducible? | read where | verdict |
|---|---|---|---|
| `pident` [3] | yes, as `100*m/b` per segment | **nowhere** | dead field; but it is the **only** place `--pid` is enforced in the minimap2 arm, so compute it correctly anyway |
| `bitscore` [4] | no | line 878 only | **used as a tiebreak that sets emitted coordinates.** Do not proxy — replace with matched bases in both arms (Stage 0) |
| `evalue` | no | nowhere (parsed, discarded) | emit `NA`; the *search* filter it represents is replaced by the per-segment `--pid` + `--hsp` floors, whose adequacy is argued arithmetically above and measured as denominator (d) |
| array order | no | 4 sites read `[0]` or first-passing | **not a field, but part of the contract.** Impose an explicit sort at ingest (Stage 0) |

---

## 5. THE EQUIVALENCE TEST

This is the deliverable. It is falsifiable, it is pre-registered, and it replaces the metric that
failed twice.

**What it must not be.** Neither `chunks with ≥1 hit` (saturated at 791/791) nor
`(chunk, contig) pairs with ≥1 hit` (~100% while 6.78% of diagonals were gone, 72.9% of them on
pairs that *were* recovered) can see the loss. A chunk that lost 4 of its 5 hits scores 1.0 on both.
**The unit is the HSP, matched on interval overlap.**

### 5.1 The gold bundle (exact paths)

| fixture | contents | truth | what it tests |
|---|---|---|---|
| `proto/mini/` | 3 × *A. oryzae*, 38 captains | `dr_truth.bed` | **the baseline that already failed: blastn `RELOCATED = 11`** |
| `proto/syn3/` | 9 labelled synthetic cases | `truth.tsv` | `SAME_SITE_INDEL`, `SAME_SITE_INVERTED`, `SPLIT_REVCOMP` — the only inverted and indel coverage that exists today |
| `proto/gold5/` | 5 genomes (`aspluc8`, `fusoxy12`, `fusoxy70`, `fuspro9`, `verdah1`), 43 captains | `truth.tsv` (starbase curated), `lifted.tsv` | curated boundaries incl. `verdah1`'s 22,868 bp nested block |
| `proto/gold6asp/` | 6 *Aspergillus*, 84 captains | `truth.tsv`, `lifted.tsv` | incl. `aspluc6`'s 268,560 / 53,468 bp nested blocks |
| `proto/hisbench/` | 3 × *Histoplasma*, 197 captains, 563 contigs | `insert_truth.tsv`, `relocate_corpus.tsv` | scale; the fixture the 6.78% HSP loss was measured on |

Both arms run with `PERL_HASH_SEED=0 PERL_PERTURB_KEYS=0` (as `aux/relocate-regress.sh` already
does), identical `--length`, identical thread count, and — for the minimap2 arm — an `--mmdb` built
from the same FASTA set as the BLAST database.

### 5.2 Level 1 — HSP-set diff (`aux/relocate-hitdiff.py`)

Input: the two `<prefix>.r<round>.chunks.blastn` files, which are the same format by construction
(§3.1). Concatenate rounds; the walk sees them concatenated (lines 525, 576).

**Pair key:** `(chunkID, targetContig)` — exactly the `%best{$qseqid}{$sseqid}` key at line 817.

**HSP match rule** (two HSPs from opposite arms match iff **all three** hold):

1. same `sStrand` after normalisation;
2. reciprocal overlap of the **target** intervals `[sLo, sHi]` ≥ 0.5;
3. reciprocal overlap of the **query** intervals `[qstart, qend]` ≥ 0.5.

Greedy maximum matching within a pair, largest target overlap first.

**Report — every one of these, per round and pooled:**

| metric | why it exists |
|---|---|
| per-pair `recall = matched / |blastn|` — the **distribution**, and `P(recall < 1.0)` | a pooled ratio hides the 4-of-5 case; the distribution does not |
| for every blastn-only HSP: distance from the nearest surviving same-strand minimap2 alignment **on that pair**, and a flag `exceeds_maxjump` (> `--maxjump` 30,000) | probe 3: 436 of 696 recoverable-pair losses exceeded `--maxjump`, which is exactly the `if (not defined $h) { $broke = 1 }` branch at 1598 → a **premature break → a positive DIFFERENT_SITE call** |
| walks (`captainID`, side, target contig) carrying ≥1 lost HSP | probe 3 measured 9.9% |
| minimap2-only HSPs, same treatment | gains are not free: `$nPlaces` and `$rivals` are rejection counters, and probe 3 measured 27 `(chunk, target-genome)` units newly over `--maxhopplaces` |
| **(a)** distribution of HSPs per `(chunk, contig)` | the walk's actual input; the baseline claim of 18.7% multi-HSP pairs predates this corpus and nothing re-measures it |
| **(b)** distribution of **distinct target contigs per chunk per target genome** | this is literally what GUARD 1 (1462–1467) and GUARD 3 (1499–1511) count |
| **(c)** `capAnchors` distribution | a point mass at 1 means the anchor-selection loop at 878–896 is **dead** and nothing else says so |
| **(d)** rows dropped by each converter floor (`--pid`, `--hsp`, `--anchorhsp`, gap-split, end-trim) | **zero under blastn by construction**; under minimap2 this is where the indel-spanning chunks go |
| number of realised minimap2 index parts | R8 |

Denominators (a)–(d) must be printed by `Blast_chunks` **in both arms, every run** — today the module
reports query volume (line 746) and ambiguous-chunk count (740) and never reports how much it
*found*, which is why both previous measurements of this question could not see their own loss.

### 5.3 Level 2 — call diff (`aux/relocate-calldiff.py`)

Input: the two `<prefix>.stats` files.

**Row key:** `(captainID, tgtContig)` — stats columns 0 and 8. That is the row identity the file
already documents (`nComparisons` counts `(captain, target contig)` comparisons).

**Comparison is EXACT EQUALITY, not tolerance.** This is deliberate and it is the only reason the
test can see the 1 bp off-by-one that `relocate-regress.sh` (`edge_median_bp` already 1) and
`compare_to_starbase.py` (`--slop 2000`) cannot.

Compared fields, by stats index:

```
3  srcBegin      4  srcEnd       6  sharedSpan    9  tgtBegin     10 tgtEnd
11 nColinearL    12 nColinearR   13 beyondL       14 beyondR
15 elsewhereL    16 elsewhereR   17 flankAlnL     18 flankAlnR
19 nHopsL        20 nHopsR       21 refinedL      22 refinedR     23 capAnchors
24 intCov        25 sideCallL    26 sideCallR     27 siteCall     28 elementCall
29 measuredL     30 measuredR    31 warnings      35 ewBlockL     36 ewBlockR
37 tier          38 unresolvedSide  39 unresolvedReason  40 unresolvedSpanBp
53 flankPidL     54 flankPidR
```

Report as four classes, never pooled: **rows in blastn only** · **rows in minimap2 only** ·
**rows present in both with ≥1 differing field** (broken out per field) · **identical rows**. A lost
row is not necessarily a lost call — it can be a moved one, so both one-sided classes matter.

`flankAlnL`/`flankAlnR` and `sideCall*` are what catch §1.3: they change even though blastn ran the
flank test, because the *window* moved.

### 5.4 Level 3 — captain roll-up

**Key:** `captainID` in `<prefix>.captains.tsv`. Compare `verdict` and `unpoweredReason`. This is the
only level that can see a captain silently demoted to `NOT_TESTED`, which the run log renders as
"no target genome carried a comparable copy" — a claim about biology. Note the per-captain
reconciliation at 2400–2415 is an **identity over buckets**, so a lost call moves
RELOCATED → FOUND_SAME_SITE or NOT_TESTED and the buckets still sum; the bucket totals are not
evidence and must not be reported as the result.

### 5.5 Level 4 — truth

- `aux/relocate-regress.sh <build> proto/syn3` → append one row per arm to `aux/relocate_regress.tsv`
  (append-only; never rewrite history).
- `proto/compare_to_starbase.py <arm>.stats <dr_positive.bed> --slop 2000` on `gold5` and
  `gold6asp` — recovery and accuracy reported separately, per arm.
- `proto/mini`: the `RELOCATED` count against the blastn baseline of **11**.
- Two-sided nested-block check that needs no sweep: `verdah1` (22,868 bp, crossable) must not change;
  `aspluc6` (268,560 / 53,468 bp) must not change *in this plan* — it is §2's target, not §4's, and a
  backend change that moves it is confounding two experiments.

### 5.6 Determinism probe (separate run, required)

Rebuild `--mmdb` with the genome order **shuffled**, rerun the minimap2 arm, and diff Level 2 against
itself. Any non-empty diff proves the hit set is not a function of the inputs alone (R8). Also record
the realised index-part count in both runs.

---

## 6. STAGED ROLLOUT, WITH KILL CRITERIA

### Stage 0 — make the contract explicit, **in the blastn arm only**

No minimap2. Changes to `main/relocate`:

1. Replace the index-4 payload with **matched bases** (`int(length*pident/100 + 0.5)`); line 878's
   sort is unchanged in form.
2. **Sort each `%best{$q}{$c}` array descending by index 4 at ingest**, immediately after the parse
   loop, with a comment naming the four `[0]`-reading sites (1683 / 1499 / 1776 / 1783).
3. Emit denominators (a)–(d) from `Blast_chunks` every run.
4. Add `--backend` (accepts only `blastn`) and `--mmdb` plumbing, plus the `--pid < 82` refusal, both
   inert.
5. Append `backend` and `mm2Segments` to the stats header **after `flankPidR` (index 54), never
   mid-record** — the append-only rule at lines 2456–2463 exists because ten Python consumers index
   that layout positionally, and a mid-record insert once made `elementCall(28)` read `sideCallR`
   with no exception raised anywhere.

**Acceptance: the Level 2 + Level 3 diff against the pre-Stage-0 build is EMPTY on all five
fixtures.** Any diff is a Stage 0 bug. This is what separates "the contract was wrong" from
"minimap2 is different," and without it every later disagreement has two possible causes.

### Stage 1 — the converter, offline, unwired

`aux/paf2blast6.pl`, standalone, PAF on stdin → outfmt 6 on stdout, flags `--pid --hsp --anchorhsp
--gapsplit --trimwin`. Unit fixtures (rebuild them; the probes' live in scratch):

exact copy · reverse-complement copy · target-insertion sweep G ∈ {200, 500, 1000, 2000, 3000, 5000,
8000, 12000} · source-side deletion · 2-locus paralogue (99% + 94% on one contig) · 4-locus
paralogue array · 8-copy identity gradient across contigs · 200-copy repeat across 200 contigs ·
anchors at 300 / 474 / 531 / 880 / 2167 bp at 90 / 92 / 94 / 96 / 100% · the specific
92.7% / 772 bp blastn anchor that minimap2 extends to 86.5% / 1,709 bp.

**Acceptance:** all four §3.4 post-conditions assert clean; on a single-copy, indel-free fixture the
converter output is byte-identical to blastn's outfmt 6 **modulo columns 9 and 10**; on the
insertion sweep every G produces ≥2 segments at ≥96% and **zero rows dropped by the `--pid` floor**.

### Stage 2 — wired, opt-in, small fixtures

`--backend minimap2` (default remains `blastn`). Run the full §5 test on `proto/mini` and
`proto/syn3`.

### Stage 3 — the gold bundle

Full §5 on `gold5`, `gold6asp`, `hisbench`, plus §5.6.

### Stage 4 — **precondition, not follow-up**: a fixture the current ones cannot represent

`proto/repeatbench/`, purpose-built with: competing paralogues at 90–95% identity on one contig and
across contigs · a tandem repeat array · an inverted copy · cargo indels at 500 / 1000 / 3000 /
8000 bp · captains at 474 and 880 bp · ≥20 target genomes so the index actually splits.

The existing acceptance set cannot arbitrate this change and must not be asked to: `syn3` is 9 cases
over 2 genomes with no paralogues and no repeat array and an `edge_median_bp` already reading 1 over
8 edges; `hisbench` is three near-identical *Histoplasma* genomes where 39 of 800 queries are
anchors and 6 are under 1,500 bp. The population that motivated this change — Cenococcum 180 Mb,
Tuber 153 Mb, Blastomyces — is the population these fixtures cannot represent.

### Stage 5 — one stalled genus in production, both arms

Single genus, `--backend minimap2` and `--backend blastn`, full §5 diff. Only if that diff is empty
does the flag get documented as production-ready.

**The default never flips in this plan.** Every row records which backend produced it
(`RELOCATE_IMPROVEMENTS` §4's own rule), and no run mixes backends within one comparison.

### 6.1 KILL CRITERIA — pre-registered. Any one firing means **do not ship**.

| # | criterion | stage | why this number |
|---|---|---|---|
| **K-A** | Any row where `elementCall` moves from a truth-**correct** value to a truth-**incorrect** value on any fixture with truth. **One row is enough.** | 2–4 | The module's deliverable is a call, not a rate. |
| **K-B** | `proto/mini` `RELOCATED` ≠ **11**. | 2 | The measured blastn baseline. Naive gave 0; tuned gave 9. Both are kills. |
| **K-C** | Per-pair HSP recall < 1.0 on **> 2%** of `(chunk, contig)` pairs, **or** any blastn-only HSP whose nearest survivor exceeds `--maxjump` on **> 0.5%** of walks. | 2–4 | Probe 3 measured 6.78% and 9.9% at `-P -f 0` on the *easiest* fixture available. If the flag set here cannot beat those on the same fixture, it has not fixed anything. |
| **K-D** | The `capAnchors` distribution differs at all, **or** any captain's `nCapCands` drops. | 2–4 | A point mass at 1 means the anchor-selection loop is dead and every downstream boundary rests on an unvalidated anchor. |
| **K-E** | Any Level-2 field differs with **no adjudicable cause** — i.e. it cannot be traced to a specific HSP present in one arm and absent in the other. | 2–5 | An unexplained call change is order-dependence or index-split non-determinism, and neither is fixable by tuning. |
| **K-F** | The Stage 0 diff is non-empty. | 0 | Blocks everything; the two error sources are no longer separable. |
| **K-G** | The §5.6 determinism probe produces a non-empty diff. | 3 | The hit set is not a function of the inputs. |
| **K-H** | **Throughput.** The *correct* flag set — `-c -x asm20 -P -f 0 --end-bonus 100` plus segment splitting — is **< 2× faster than blastn** on a repeat-rich production-shaped benchmark, measured with the same flags as the correctness run. | 3, 5 | The published 6.8× was measured with the loss switched on (`--secondary=no`); probe 1 measured **4.27 s / 75% of hits gone** vs **6.95 s / all hits** vs blastn's 30.1 s, i.e. 4.3× for the semantics-preserving arm. `-f 0` and the segment split cut further. If the correct backend is not materially faster, **keep blastn and attack §5 of `RELOCATE_IMPROVEMENTS` instead** — `-max_target_seqs 1000000` with no culling limit, which is the documented source of the hit explosion and a far cheaper fix. |

Two of these deserve a plain statement: **the plan expects K-B and K-C to fire.** Probe 4's tuned arm
already lost 2 of 11 calls. If the segment split, `-P -f 0`, the explicit ingest sort and
`--end-bonus 100` do not close that gap on `proto/mini`, the honest conclusion is that this backend
does not reproduce blastn at relocate's operating point and the throughput problem must be solved
elsewhere.

---

## 7. RISKS, RANKED — and whether the equivalence test catches them

Ordered by expected damage. **The "NOT caught" entries are the important ones.**

**R1. Merged record + identity filter deletes indel-spanning chunks → a fabricated synteny break.**
A 96.7% alignment computes to 60.4% and is deleted; the chunk then has no row and `Walk_side` emits a
boundary. Fires on cargo indels > ~540 bp, i.e. on exactly what §4a exists to cross.
*Caught:* **yes** — Level 1 denominator (d) is nonzero and Level 1 shows blastn-only HSPs with no
survivor; Level 2 shows `elementCall`/`sharedSpan` moving. *But* only if the fixture contains indels
in that band — `syn3`'s `SAME_SITE_INDEL` and `gold5`/`gold6asp`'s `containNested` blocks do; Stage 4
must add the 500–3000 bp band explicitly. Mitigated by **design** (§3.4), not by the test.

**R2. Chain pruning disables the hop guards, and the failure ADDS calls.**
`nPlaces` and `rivals` are rejection counters. Measured flip at the default threshold: blastn 8
places → hop rejected; asm20 3 places → hop accepted. The fired hop then disables the
`assembly_join` route to UNSCORABLE (line 1697).
*Caught:* **partially, and the test cannot size it.** Level 1 denominator (b) sees it directly and
Level 2 sees `nHopsL/R`; but the gold fixtures are 3–6 closely-related genomes and probe 3's 27
newly-over units on near-identical *Histoplasma* is explicitly "a floor, not a ceiling" — it scales
with repeat content and database size, neither of which the bundle varies. **This is the risk the
equivalence test measures on the wrong population.** Only Stage 4 + Stage 5 bound it.

**R3. The flank window's *position* is inherited from the walk, so keeping CLASSIFY on blastn
protects nothing (§1.3).**
*Caught:* **yes** — `flankAlnL/R`, `flankPidL/R` and `sideCall*` are all in Level 2. The danger is not
detection, it is that `RELOCATE_IMPROVEMENTS` §4 states the opposite, so a reader may skip the test
believing the split is already safe. That claim is hereby withdrawn.

**R4. Order-dependence at the four `[0]`-reading sites.**
9.1% of multi-alignment PAF pairs are out of `AS:i` order vs 0% of blastn pairs; line 1683's `last`
is unconditional so row 1 is the only row ever seen.
*Caught:* **NO, not reliably.** An order flip changes a call **without changing any count**, and if
the arbitrary choice happens to agree on the gold bundle it will not agree on production. There is no
observable. Mitigated **only by design** — the Stage 0 explicit sort — whose correctness is proven by
its empty diff under blastn, not by the equivalence test.

**R5. The 1 bp off-by-one, one-sided, inflating `sharedSpan` on every left-measured call.**
*Caught:* **yes, but only because Level 2 is exact equality.** `aux/relocate-regress.sh` **cannot**
(`edge_median_bp` already reads 1 over 8 edges on a fixture with no paralogues); `compare_to_starbase.py`
**cannot** (bins at 2 kb; its recorded StarBase errors are 121, 319, 607 bp). If anyone relaxes Level 2
to a tolerance, this becomes invisible and silently invalidates the one claim relocate is validated on.

**R6. Strand-blind conversion → every row `'+'` → every orientation guard inert.**
*Caught:* **yes**, by Stage 1 post-condition 3 (round-trip assertion) before it can reach a fixture,
and by `syn3`'s `SAME_SITE_INVERTED` / `SPLIT_REVCOMP` at Stage 2. Note the failure produces **more**
movement claims, so a call-count check reads it as a gain.

**R7. Captain-anchor loss deletes an entire `(captain, target contig)` comparison, and the output
states it as biology.**
`--anchorhsp 300` gates on `length`, and `alen` runs 0–20 bp short of blastn's on short queries
(measured: a 300 bp anchor's pass rate 4/5 → 2/5).
*Caught:* **the test measures the right thing on the wrong sample.** Level 3 sees
`verdict = NOT_TESTED` and `unpoweredReason`, but 39 of 800 queries in `hisbench` are anchors and 6
are under 1,500 bp, while the real captain distribution is 474–2,167 bp with the failures concentrated
at 474–880. A **separate anchor-only benchmark at the production length distribution** is required at
Stage 4; `--end-bonus 100` is a mitigation, not a proof.

**R8. Index batch splitting makes the hit set a function of genome *order*.**
Measured: `-I` alone moved 51 / 148 / 200 alignments and 1 / 3 / 13 primaries.
*Caught:* **NO by a single equivalence run** — it needs the dedicated §5.6 probe. Mitigated by `-P`
(which prunes nothing, so per-batch selection has nothing to select) plus `--split-prefix`, and made
auditable by logging the realised part count. Whether a real relocate target set crosses `-I 8G` is
**unverified**; at ~40 Mb per fungal genome, 200+ genomes does.

**R9. Choosing `1 − de:f` over `nmatch/blen` silently redefines `--pid`.**
Up to +70 pp apart; 9.2% swing in retained pairs.
*Caught:* **yes**, Level 1 denominator (d). Mitigated by design. Note `aux/relocate-dendro.py`
legitimately uses `de` for a distance — the idiom exists in this repo and must not be copied here.

**R10. minimap2 extends through diverged shoulders where blastn's local HSP stops, so a whole-block
identity floor deletes hits blastn kept.** Worked case: blastn 772 bp @ 92.7% → minimap2 1,709 bp @
86.5%, deleted by a ≥90 filter.
*Caught:* **yes** at Level 1 (a blastn-only HSP on a pair whose minimap2 alignment was dropped by the
`--pid` floor, visible in denominator (d)). The **mitigation is the one design element in this plan
with no measurement behind it**: the `--trimwin 200` sliding-window end-trim in §3.4. Stage 1 must
measure it on this exact case and report what it costs elsewhere, or it should be dropped in favour of
accepting the loss and reporting it.

**R11. Throughput does not survive correctness.**
*Caught:* **yes**, K-H — provided the benchmark uses the correctness flag set on a repeat-rich genome.
A benchmark on a clean genus cannot be extrapolated, because the mechanism delivering the speed
(`-p 0.8`, `-N 50`, `-f 0.0002`) **is** the mechanism deleting the evidence, and both scale with repeat
content.

**R12. `--pid` acquires two meanings in one run** — per-segment `nmatch/blen` at site A, blastn
`-perc_identity` at site C, nucmer `-i` at site D.
*Caught:* **NO.** Nothing compares a flag's meaning across sites. Mitigation: print the realised
meaning of `--pid`, `--flankpid` and `--minintcov` per site in the run header, next to the backend name.

**R13. Both aligners miss the same true homology.**
*Caught:* **NO, structurally.** Every level of this test is a *relative* comparison against blastn.
Neither hit set was ever validated against sequence — probes 1 and 3 both state this explicitly. The
test proves equivalence, never correctness, and the only correctness evidence available is Level 4's
curated truth on 5 fixtures.

---

## 8. Deliverables

| path | what |
|---|---|
| `main/relocate` | Stage 0 contract changes; `Search_chunks` dispatch around `Blast_chunks`; `--backend`, `--mmdb`, `--gapsplit`, `--trimwin`; `--pid < 82` refusal; denominators (a)–(d) in the round log; `backend` + `mm2Segments` appended after stats index 54 |
| `aux/paf2blast6.pl` | PAF → outfmt 6, with the CIGAR segment split, the end-trim, the four asserted post-conditions, and per-floor drop counts on STDERR |
| `aux/relocate-hitdiff.py` | Level 1, keyed `(chunkID, targetContig)` + reciprocal-overlap HSP matching |
| `aux/relocate-calldiff.py` | Levels 2 and 3, keyed `(captainID, tgtContig)` and `captainID`, **exact equality** |
| `aux/relocate-backend-ab.sh` | driver: both arms over the gold bundle, both differs, `compare_to_starbase.py`, `relocate-regress.sh`, the §5.6 determinism probe, one summary row per arm |
| `proto/repeatbench/` | the Stage 4 fixture (paralogues, repeat array, inversion, cargo-indel band, short captains, ≥20 genomes) |

## 9. One-line verdict

Convert `Blast_chunks` only, behind an opt-in flag, with `minimap2 -c -x asm20 -P -f 0
--end-bonus 100` and a mandatory CIGAR segment split; leave `Flank_homology`, `Refine_boundary` and
`Interior_coverage` on blastn/nucmer permanently; and ship nothing until an HSP-set-plus-call diff on
the gold bundle is clean — expecting, on the one end-to-end measurement that exists, that it will not
be.
