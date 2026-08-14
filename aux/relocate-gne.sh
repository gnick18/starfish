#!/bin/bash
# relocate-gne.sh -- pick --maxjump / --maxgapbp from DATA instead of from a fixture anecdote.
#
# Inspired by cblaster's `gne` (gene neighbourhood estimation), which sweeps the maximum intergenic
# distance and plots how cluster COUNT and cluster SIZE respond, so the user chooses the threshold at
# the point the curves flatten rather than guessing one.
#
# The same question exists here. relocate's walk tolerates a discontinuity up to --maxjump bp between
# consecutive chunks, and up to --maxgapbp of internal difference. Both are currently justified by a
# single fixture: "measured on the oryzae fixture ... 60 kb and 120 kb give the same answer as 30 kb,
# so this is a floor in the data rather than a fitted value". That may well be right, but it is one
# genome, and the claim is reproducible in about ten minutes on any fixture. This makes it so.
#
#   ./relocate-gne.sh -b caps.bed -a assemblies.tsv -d gdb -i tyr -o out [-p prefix] \
#                     [-j "10000,20000,30000,60000,120000"] [-g "15000,30000,60000"]
#
# *** READ TWO CURVES, NOT ONE. THIS IS THE WHOLE POINT. ***
# Raising the tolerance buys calls -- a walk that used to stop at a cargo block now crosses it and
# reports DIFFERENT_SITE instead of SAME_SITE. It also costs correctness: a large enough tolerance
# lets the walk leap a GENUINE boundary into unrelated sequence, and that shows up as sharedSpan
# inflating without bound rather than as an error message. So the value you want is where
#
#     n_calls has SATURATED   and   median sharedSpan has NOT yet taken off.
#
# Reading only the call count picks the largest value on the sweep every time, which is exactly the
# false-positive direction. If span is still climbing where calls have flattened, the extra calls are
# the walk running away, not new biology.
#
# Cost note: this re-runs the search at every point. That is fine at FIXTURE scale (a 4-genome BLAST
# db is ~2 min, so a 6-point sweep is ~12 min) and is the wrong shape at corpus scale -- relocate
# already writes its hits to <outdir>/<prefix>.r<round>.chunks.blastn and never deletes them, so a
# corpus-scale sweep should reuse those and re-walk rather than re-search.
set -uo pipefail

BED=""; ASM=""; DB=""; IDTAG=""; OUTDIR=""; PREFIX="gne"
JUMPS="10000,20000,30000,60000,120000"
GAPS=""
RELOCATE="${RELOCATE:-$(dirname "$0")/../main/relocate}"

usage() { sed -n '2,32p' "$0"; exit "${1:-1}"; }

while getopts "b:a:d:i:o:p:j:g:h" o; do
  case "$o" in
    b) BED=$OPTARG ;; a) ASM=$OPTARG ;; d) DB=$OPTARG ;; i) IDTAG=$OPTARG ;;
    o) OUTDIR=$OPTARG ;; p) PREFIX=$OPTARG ;; j) JUMPS=$OPTARG ;; g) GAPS=$OPTARG ;;
    h) usage 0 ;; *) usage 1 ;;
  esac
done
[ -z "$BED" ] || [ -z "$ASM" ] || [ -z "$DB" ] || [ -z "$IDTAG" ] || [ -z "$OUTDIR" ] && usage 1
[ -s "$BED" ] || { echo "[FATAL] no --bed at $BED" >&2; exit 2; }
[ -x "$RELOCATE" ] || [ -f "$RELOCATE" ] || { echo "[FATAL] cannot find relocate at $RELOCATE" >&2; exit 2; }
mkdir -p "$OUTDIR" || exit 2

SWEEP="$OUTDIR/${PREFIX}.gne.tsv"
printf 'param\tvalue\tn_rows\tDIFFERENT_SITE\tDIFFERENT_SITE_WEAK\tONE_SIDED\tSAME_SITE\tUNSCORABLE\tmedian_sharedSpan\tmax_sharedSpan\trefinedL\trefinedR\n' > "$SWEEP"

# one row of the sweep table from one relocate run
tabulate() {
  local param=$1 value=$2 stats=$3
  [ -s "$stats" ] || { printf '%s\t%s\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n' "$param" "$value" >> "$SWEEP"; return; }
  awk -F'\t' -v P="$param" -v V="$value" '
    FNR==1{for(i=1;i<=NF;i++)h[$i]=i; next}
    { n++; c[$h["elementCall"]]++
      s[n]=$h["sharedSpan"]+0
      if($h["refinedL"]==1) rl++
      if($h["refinedR"]==1) rr++ }
    END{
      # median of sharedSpan; span inflation is the RISK curve and must be read beside the counts
      asort_n=n; for(i=1;i<=n;i++) v[i]=s[i]
      for(i=1;i<n;i++) for(j=i+1;j<=n;j++) if(v[j]<v[i]){t=v[i];v[i]=v[j];v[j]=t}
      med=(n>0)? ((n%2)? v[int(n/2)+1] : int((v[n/2]+v[n/2+1])/2)) : 0
      printf "%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n", P, V, n,
        c["DIFFERENT_SITE"]+0, c["DIFFERENT_SITE_WEAK"]+0, c["ONE_SIDED"]+0,
        c["SAME_SITE"]+0, c["UNSCORABLE"]+0, med, v[n]+0, rl+0, rr+0
    }' "$stats" >> "$SWEEP"
}

# relocate needs Fishtank::Utils on @INC. The container ships it at /opt/conda/envs/starfish/lib and
# the production job passes it with -I; omitting it is a perl COMPILE failure, which exits 2 and
# produces no stats -- every sweep point then tabulates as NA. Honour FISHTANK_LIB, fall back to the
# container path, and otherwise try the fork's own lib/ so this runs outside a container too.
FISHTANK_LIB="${FISHTANK_LIB:-/opt/conda/envs/starfish/lib}"
PERLI=()
[ -d "$FISHTANK_LIB" ] && PERLI+=(-I "$FISHTANK_LIB")
_forklib="$(dirname "$0")/../lib"
[ -d "$_forklib" ] && PERLI+=(-I "$_forklib")
if ! perl "${PERLI[@]}" -c "$RELOCATE" >/dev/null 2>&1; then
  echo "[FATAL] relocate will not compile. Fishtank::Utils not found on @INC." >&2
  echo "        tried: ${PERLI[*]:-<none>}" >&2
  echo "        set FISHTANK_LIB=/path/to/dir/containing/Fishtank/Utils.pm" >&2
  exit 3
fi

run_one() {
  local param=$1 value=$2; shift 2
  local tag="${PREFIX}.${param}${value}"
  echo "[gne] $param=$value"
  perl "${PERLI[@]}" "$RELOCATE" -a "$ASM" -d "$DB" -b "$BED" -i "$IDTAG" -x "$tag" -o "$OUTDIR" "$@" \
       > "$OUTDIR/${tag}.log" 2>&1
  local rc=$?
  [ $rc -ne 0 ] && echo "[gne]   relocate exit $rc (see $OUTDIR/${tag}.log)" >&2
  tabulate "$param" "$value" "$OUTDIR/${tag}.relocate.stats"
}

IFS=',' read -ra JV <<< "$JUMPS"
for v in "${JV[@]}"; do run_one maxjump "$v" --maxjump "$v"; done

if [ -n "$GAPS" ]; then
  IFS=',' read -ra GV <<< "$GAPS"
  for v in "${GV[@]}"; do run_one maxgapbp "$v" --maxgapbp "$v"; done
fi

echo
echo "=== sweep written to $SWEEP"
column -t -s"$(printf '\t')" "$SWEEP" 2>/dev/null || cat "$SWEEP"

# ---- plot -------------------------------------------------------------------------------------
# Emit an Rscript the way locus-viz and pair-viz do, and run it when Rscript is on PATH. R is NOT in
# the starfish container (nor is it needed to produce the table), so a missing R must degrade to a
# clear message plus a script the user can run anywhere -- never to a failed sweep.
#
# TWO PANELS SHARING AN X AXIS, never one dual-axis plot. The whole point is that the gain curve and
# the risk curve are different quantities; overlaying them on twin axes invites reading the shape of
# one as the scale of the other, and the visual would then argue for the largest value on the sweep.
RPLOT="${SWEEP%.tsv}.R"
cat > "$RPLOT" <<RSCRIPT
#!/usr/bin/env Rscript
# Auto-generated by relocate-gne.sh. Sweep of relocate's walk tolerances.
library(ggplot2)
d <- utils::read.table("$(basename "$SWEEP")", header = TRUE, sep = "\t")
d <- d[!is.na(d\$n_rows), ]

calls <- do.call(rbind, lapply(
  c("DIFFERENT_SITE", "DIFFERENT_SITE_WEAK", "ONE_SIDED", "SAME_SITE"),
  function(k) data.frame(param = d\$param, value = d\$value, panel = "calls (gain)",
                         series = k, y = d[[k]])))
span <- data.frame(param = d\$param, value = d\$value, panel = "median sharedSpan bp (risk)",
                   series = "median_sharedSpan", y = d\$median_sharedSpan)
long <- rbind(calls, span)

p <- ggplot(long, aes(x = value, y = y, colour = series)) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.8) +
  facet_grid(panel ~ param, scales = "free", switch = "y") +
  scale_x_log10() +
  labs(x = "tolerance (bp, log scale)", y = NULL, colour = NULL,
       title = "relocate walk-tolerance sweep",
       subtitle = paste("Take the value where CALLS have saturated but median SPAN has not yet",
                        "climbed.\nCalls still rising = tolerance too low. Span climbing while",
                        "calls are flat = the walk is\nleaping real boundaries.")) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", strip.placement = "outside",
        plot.subtitle = element_text(size = 8.5, lineheight = 1.15))

ggsave("$(basename "${SWEEP%.tsv}").pdf", p, width = 9, height = 6)
cat("wrote $(basename "${SWEEP%.tsv}").pdf\n")
RSCRIPT
chmod +x "$RPLOT"

if command -v Rscript >/dev/null 2>&1; then
  ( cd "$(dirname "$SWEEP")" && Rscript "$(basename "$RPLOT")" ) \
    || echo "[gne] Rscript failed; the table and $RPLOT are still valid" >&2
else
  echo "[gne] Rscript not on PATH -- wrote $RPLOT to run wherever R is available (ggplot2 only)."
fi

# no-dependency fallback so the SHAPE is visible even with no R: normalise each series to its own
# max and print it, because the shape is what the decision needs, not the absolute height
echo
echo "=== shape (each series scaled to its own maximum; . = low, # = high)"
awk -F'\t' '
 NR==1{next}
 $3=="NA"{next}
 { p[NR]=$1; v[NR]=$2; ds[NR]=$4+$5+$6; sp[NR]=$9; n=NR
   if(ds[NR]>mds) mds=ds[NR]; if(sp[NR]>msp) msp=sp[NR] }
 END{
   printf "  %-9s %9s  %-22s %-22s\n", "param", "value", "boundary calls", "median sharedSpan"
   for(i=2;i<=n;i++){
     if(v[i]=="") continue
     bc=(mds>0)? int(20*ds[i]/mds) : 0; sc=(msp>0)? int(20*sp[i]/msp) : 0
     b=""; s=""
     for(j=0;j<20;j++){ b=b (j<bc?"#":"."); s=s (j<sc?"#":".") }
     printf "  %-9s %9s  %s %-5d %s %d\n", p[i], v[i], b, ds[i], s, sp[i]
   }
 }' "$SWEEP"
echo
echo "READ IT AS TWO CURVES. Take the value where the CALL columns have stopped rising but"
echo "median_sharedSpan has not started climbing. Calls still rising  => tolerance too low."
echo "Span climbing while calls are flat => the walk is leaping real boundaries; back off."
echo "max_sharedSpan approaching --length's maximum is the same warning in its loudest form."
