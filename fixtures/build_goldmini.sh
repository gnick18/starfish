#!/bin/bash
set -uo pipefail
T=/staging/gnickles/goldbench/goldbench_20260814.tar
D=~/goldmini
OMES="fuscul2 fuscul3 fusoxy12 fusoxy13 cocsat1 bipsor2"
rm -rf "$D"; mkdir -p "$D/genomes"; cd "$D" || exit 1
tar xf "$T" ./captains.bed ./assembly.tsv ./map.tsv 2>/dev/null
for o in $OMES; do tar xf "$T" ./genomes/${o}.fna 2>/dev/null; done
: > assembly.mini.tsv
for o in $OMES; do grep -E "^${o}\b" assembly.tsv >> assembly.mini.tsv; done
: > captains.mini.bed
for o in $OMES; do awk -v o="$o" -F'\t' 'index($1, o"_")==1' captains.bed >> captains.mini.bed; done
echo "genomes: $(ls genomes | wc -l)"
echo "assemblies: $(wc -l < assembly.mini.tsv)"
echo "captains: $(wc -l < captains.mini.bed)"
du -sh "$D" | cut -f1
tar czf ~/goldmini.tar.gz -C ~ goldmini/genomes goldmini/assembly.mini.tsv goldmini/captains.mini.bed goldmini/map.tsv 2>/dev/null
ls -la ~/goldmini.tar.gz | awk '{printf "tarball: %.0f MB\n", $5/1048576}'
