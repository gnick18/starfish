#!/bin/bash
# End-to-end on starfish's OWN example genomes, inside the dev container -- producing exactly the
# output a user gets, with gene models, so the HTML lane can be built against real artifacts
# instead of fabricated ones.
#
#   docker build --platform linux/amd64 -f apptainer/Dockerfile.dev -t starfish-dev .
#   docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work starfish-dev \
#          bash aux/demo-pipeline.sh
#
# WHY THIS DATASET. examples/ ships 6 Macrophomina phaseolina genomes with assemblies, GFF3 gene
# models (3,639-7,016 genes each) and eggNOG annotations. It is the tool's own reference set, which
# makes it the right control for a shipped tool -- and it is the only local dataset where gene
# models and relocate output can exist for the SAME genomes. The goldbench corpus has relocate
# output and no genes; the example set had genes and no relocate output. This closes that.
#
# WHAT THIS IS NOT: a benchmark. No accuracy number should be taken from it. It exists so the HTML
# has real gene arrows, a real BUSCO strip and a real .captains.tsv to render, and so the
# demo-pipeline itself is something a user can read to see what relocate consumes and emits.
set -euo pipefail

OUT="${1:-demo_out}"
EX=examples
IDTAG=dem
mkdir -p "$OUT"

# --- 1. assembly manifest: genomeID <TAB> path. genomeID must match the GFF contig prefix, which
#        for this set is the file stem (mp040 -> mp040_cc1-1 ...).
: > "$OUT/assembly.tsv"
for f in "$EX"/assembly/*.fasta; do
  printf '%s\t%s\n' "$(basename "${f%.fasta}")" "$(cd "$(dirname "$f")" && pwd)/$(basename "$f")" >> "$OUT/assembly.tsv"
done
echo "[demo] $(wc -l < "$OUT/assembly.tsv") genomes"

# --- 2. GFF manifest for annotate's intersect step: it needs the EXISTING gene models so captain
#        calls can be reconciled with them rather than duplicated.
: > "$OUT/gff.tsv"
for f in "$EX"/gff3/*.final.gff3; do
  printf '%s\t%s\n' "$(basename "${f%.final.gff3}")" "$(cd "$(dirname "$f")" && pwd)/$(basename "$f")" >> "$OUT/gff.tsv"
done

# --- 3. annotate: de novo, HMM-validated captain calls. This is the step that needs metaeuk and
#        bedtools, and the only reason the container exists.
perl main/annotate \
  -a "$OUT/assembly.tsv" \
  -g "$OUT/gff.tsv" \
  -p db/YRsuperfams.p1-512.hmm \
  -P db/YRsuperfamRefs.faa \
  -i "$IDTAG" -x demo -o "$OUT/ann" 2>&1 | tail -20

# --- 4. consolidate the de novo calls with the existing models
perl main/consolidate -o "$OUT/cons" -g "$OUT/gff.tsv" \
  -G "$OUT/ann/demo.filt_intersect.gff" -x demo 2>&1 | tail -10 || true

# --- 5. sketch: emits the captain .bed relocate takes as --bed
perl main/sketch -m 10000 -q db/YRsuperfams.p1-512.hmm -g "$OUT/cons/demo.gff" \
  -i "$IDTAG" -x demo -o "$OUT/sketch" 2>&1 | tail -10 || true

# --- 6. one BLAST database over every assembly, which is what relocate searches
cat "$EX"/assembly/*.fasta > "$OUT/all.fna"
makeblastdb -in "$OUT/all.fna" -out "$OUT/demodb" -dbtype nucl -parse_seqids > /dev/null
echo "[demo] blast db built"

# --- 7. relocate. --prefilter is ON: the A/B measured it LOSSLESS (base_only=pref_only=0 across
#        8 chunks) at a median 1.65x, so there is no reason to run without it.
perl main/relocate \
  -a "$OUT/assembly.tsv" -d "$OUT/demodb" \
  -b "$OUT/sketch/demo.bed" -i "$IDTAG" \
  -x demo -o "$OUT/relocate" --prefilter --length 1000-1500000 2>&1 | tail -20

echo "[demo] relocate outputs:"
ls -1 "$OUT/relocate"

# --- 8. the HTML, with the REAL gene models. relocate emits boundaries and never genes, so --gff
#        is the user's own annotation -- here, the consolidated one from step 4.
python3 aux/relocate-html.py "$OUT/relocate/demo.relocate.stats" \
  --gff "$OUT/cons/demo.gff" --outdir "$OUT/html"
echo "[demo] open $OUT/html/index.html"
