#!/bin/bash
# Score a relocate build against the LABELLED synthetic benchmark, and append one row per build to a
# history file. Run it on every change; plot the history with aux/relocate-regress-plot.py.
#
#   aux/relocate-regress.sh <commit-ish|path-to-relocate> [fixture-dir] [history-tsv]
#   aux/relocate-regress.sh HEAD
#   aux/relocate-regress.sh 0878762 proto/syn3 aux/relocate_regress.tsv
#
# WHY, 2026-08-14. Grant: "i would like plots and data showing the recall on known hits as we make
# each change to make sure we dont overtune at some point." Every threshold in this module was
# tuned against a different fixture at a different time -- --maxresumegap against nested-block
# sizes, --minelsewhere against a chunk-count distribution, --minintcov against 15 elements -- and
# nothing ever re-checked whether a later tune broke an earlier case. Two of today's thresholds
# turned out to be wrong in BOTH directions at once, which is exactly what overtuning looks like
# and exactly what this catches.
#
# THE BENCHMARK IS SYNTHETIC AND THAT IS THE POINT: proto/make_synthetic.py builds each case with a
# KNOWN answer, so recall is measured against truth rather than against another tool. Nine cases,
# and they are not all easy -- SAME_SITE_INDEL is documented in the generator as "THE FAILING CASE".
#
# WHAT IS SCORED
#   call     did elementCall match truth.tsv's expected_call for that case
#   edges    |called boundary - true boundary| in bp, per side, on the cases that SHOULD be called
#   The two are reported separately ON PURPOSE. A build can gain calls while losing edge accuracy;
#   collapsing them into one score hides precisely the trade this file exists to expose.
#
# HISTORY IS APPEND-ONLY. Never rewrite a past row: a regression series whose history can be edited
# cannot show a regression.
set -uo pipefail

REF=${1:-HEAD}
FIXDIR=${2:-proto/syn3}
HIST=${3:-aux/relocate_regress.tsv}
LEN=${4:-15000-150000}   # see the --length note at the run line; the default is fixture-scaled
FORK=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$FORK" || exit 2

command -v blastn >/dev/null || { echo "[FATAL] blastn not on PATH" >&2; exit 3; }
[ -s "$FIXDIR/truth.tsv" ] || { echo "[FATAL] no truth.tsv in $FIXDIR -- nothing to score against" >&2; exit 4; }

# Resolve the build: a path, or any commit-ish extracted to a temp file.
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
if [ -f "$REF" ]; then
	BIN="$REF"; SHA="worktree"; SUBJ=$(git diff --quiet -- main/relocate && echo "clean" || echo "UNCOMMITTED")
else
	git cat-file -e "${REF}:main/relocate" 2>/dev/null || { echo "[FATAL] no main/relocate at $REF" >&2; exit 5; }
	git show "${REF}:main/relocate" > "$WORK/relocate" || exit 5
	BIN="$WORK/relocate"; SHA=$(git rev-parse --short "$REF"); SUBJ=$(git log -1 --format=%s "$REF" | cut -c1-60)
fi
chmod +x "$BIN"
perl -I lib -c "$BIN" 2>/dev/null || { echo "[FATAL] $REF does not compile -- not scored" >&2; exit 6; }

export PERL_HASH_SEED=0 PERL_PERTURB_KEYS=0    # two sites decided calls by hash order before 21562a4
OUT="$WORK/out"; mkdir -p "$OUT"
CASES=$(awk -F'\t' '!/^#/{print $1}' "$FIXDIR/truth.tsv" | sort -u)
NCASE=0
for c in $CASES; do
	[ -s "$FIXDIR/${c}.assembly.tsv" ] || continue
	NCASE=$((NCASE+1))
	# --length MUST BE SCALED TO THE FIXTURE. The synthetic contigs are 460,000 bp and the
	# default --length max is 800,000, so the adaptive tiling runs off the end of every contig
	# and every walk dies at contig_edge -> UNSCORABLE before reaching any code under test.
	# That is not a low score, it is a NULL TEST: the first run of this harness scored eight
	# commits spanning FLANK_UNTESTABLE, --minelsewhere, the 4a bound and the verdict-leak fix
	# and returned byte-identical results for all eight (recall 0.333, same detail string).
	# A regression harness that cannot see a regression is worse than none, because its output
	# looks measured. Element is 60,000 bp at offset 200,001, so 150,000 keeps the walk inside
	# the contig with room for both flanks.
	( cd "$FIXDIR" && perl -I "$FORK/lib" "$BIN" -a "${c}.assembly.tsv" -d "${c}_db" \
	    -b "${c}.captains.bed" -i tyr -x "$c" -o "$OUT" --length "$LEN" ) > "$OUT/${c}.log" 2>&1
done
[ "$NCASE" -eq 0 ] && { echo "[FATAL] no runnable cases in $FIXDIR -- an empty benchmark is not a pass" >&2; exit 7; }

python3 - "$FIXDIR" "$OUT" "$SHA" "$SUBJ" "$HIST" "$NCASE" <<'PY'
import csv, os, sys, time
fixdir, outdir, sha, subj, hist, ncase = sys.argv[1:7]
truth = {}
for r in csv.DictReader((l.lstrip('#') for l in open(os.path.join(fixdir,'truth.tsv'))), delimiter='\t'):
    truth.setdefault(r['case'], []).append(r)

def rows(case):
    p = os.path.join(outdir, f'{case}.relocate.stats')
    if not os.path.exists(p): return []
    with open(p) as fh:
        hdr = None; out = []
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if line.startswith('#'): hdr = [x.lstrip('#') for x in f]; continue
            if hdr: out.append(dict(zip(hdr, f)))
    return out

CALLED = {'DIFFERENT_SITE', 'DIFFERENT_SITE_WEAK'}
ok = miss = wrong = nocall = 0; edges = []; per = []
for case, recs in sorted(truth.items()):
    exp = recs[0]['expected_call']
    rs = rows(case)
    # the build's verdict for a case: the strongest elementCall it produced
    calls = [r.get('elementCall','') for r in rs]
    got = ('DIFFERENT_SITE' if 'DIFFERENT_SITE' in calls else
           'DIFFERENT_SITE_WEAK' if 'DIFFERENT_SITE_WEAK' in calls else
           'SAME_SITE' if 'SAME_SITE' in calls else
           (calls[0] if calls else 'NO_ROW'))
    hit = (got == exp) or (exp == 'DIFFERENT_SITE' and got == 'DIFFERENT_SITE_WEAK')
    if not rs: nocall += 1
    elif hit: ok += 1
    elif exp in CALLED: miss += 1
    else: wrong += 1
    # edge error only where a boundary SHOULD have been called
    if exp in CALLED:
        t = {int(x['elem_start']): int(x['elem_end']) for x in recs}
        for r in rs:
            if r.get('elementCall') not in CALLED: continue
            try: b, e = int(r['srcBegin']), int(r['srcEnd'])
            except (ValueError, KeyError): continue
            ts = min(t, key=lambda s: abs(s-b)); te = t[ts]
            edges += [abs(b-ts), abs(e-te)]
    per.append(f'{case}={got}{"" if hit else "!"}')

n = len(truth)
med = sorted(edges)[len(edges)//2] if edges else -1
row = dict(when=time.strftime('%Y-%m-%dT%H:%M:%S'), sha=sha, subject=subj, fixtures=os.path.basename(fixdir),
           n_cases=n, correct=ok, missed=miss, miscalled=wrong, no_rows=nocall,
           recall=f'{ok/n:.3f}' if n else '0',
           edge_median_bp=med, edge_p90_bp=(sorted(edges)[int(.9*len(edges))] if edges else -1),
           n_edges=len(edges), detail=';'.join(per))
new = not os.path.exists(hist)
with open(hist, 'a', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(row), delimiter='\t')
    if new: w.writeheader()
    w.writerow(row)
print(f"{sha}  {subj}")
print(f"  cases {n}  correct {ok}  missed {miss}  miscalled {wrong}  no_rows {nocall}  recall {row['recall']}")
print(f"  edge median {med} bp  p90 {row['edge_p90_bp']} bp  over {len(edges)} edges")
print(f"  {row['detail']}")
print(f"-> appended to {hist}")
PY
