#!/bin/bash
# --gapresume A/B on the gap-dense synonym pair. Paired: same host, same db, same captains.
# Ground truth is known: cocsat1 and bipsor2 are the teleomorph/anamorph of ONE fungus, so any
# DIFFERENT_SITE is a false positive regardless of which arm produced it.
set -uo pipefail
run () {
  local name=$1; shift
  mkdir -p out_$name
  local t0=$(date +%s)
  perl -I ../../lib ../../main/relocate -a assembly.tsv -d gapdb -b cap.bed -i tyr \
       --length 1000-1500000 --nohop --prefilter -T 4 "$@" -x $name -o out_$name/ > $name.log 2>&1
  local rc=$?
  echo "  arm=$name rc=$rc secs=$(( $(date +%s) - t0 )) rows=$(grep -vc '^#' out_$name/$name.relocate.stats 2>/dev/null || echo 0)"
}
run base
run resume --gapresume
# call diff, keyed on the CALLS not on counts
key () { grep -v '^#' "$1" 2>/dev/null | awk -F'\t' '{print $1"\t"$3"\t"$4"\t"$5"\t"$8"\t"$9"\t"$29}' | sort; }
key out_base/base.relocate.stats  > k_base.txt
key out_resume/resume.relocate.stats > k_resume.txt
echo "  base_only=$(comm -23 k_base.txt k_resume.txt | wc -l)  resume_only=$(comm -13 k_base.txt k_resume.txt | wc -l)"
echo "DONE" > DONE.txt
