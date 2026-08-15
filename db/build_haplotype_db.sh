#!/bin/bash
# Rebuild db/haplotypes.sqlite -- the shipped haplotype reference.
#
# WHY IT IS SHIPPED PRE-BUILT: the lookup a user needs ("has this captain's element been seen
# before, and where?") requires the whole reference corpus. Recomputing it locally would mean
# shipping 14,079 element sequences and a 763 MB comparison matrix. The database is 8.7 MB.
#
# WHAT IT IS NOT: a set of verified Starships, and not a settled haplotype definition. It records
# ONE assignment (k=510 / edge 0.05 / MCL 1.5) over an element set with NO RESOLVED BOUNDARIES,
# and both facts are columns that every query surfaces. When relocate's re-run produces boundary-
# resolved elements, that is a SECOND element_set in the same file, not a replacement -- so
# "was this an artifact of unresolved boundaries?" stays answerable.
#
# Inputs live in the analysis repo (BGCs_Antismash/Integration), not here.
set -euo pipefail
I="${1:?usage: build_haplotype_db.sh /path/to/BGCs_Antismash/Integration}"
DB="$(dirname "$0")/haplotypes.sqlite"
AUX="$(dirname "$0")/../aux/haplotype-db.py"
rm -f "$DB"

# 1. the machinery element set + the incumbent assignment
python3 "$AUX" build --db "$DB" \
  --nodes "$I/machinery_nodes.txt" --elements "$I/machinery_elements.tsv" \
  --ome2species "$I/ome2species_master.tsv" --coherence "$I/hap_coherence_k510.tsv" \
  --assignment k510_j005_i15 --element-set machinery_jul23 \
  --boundary-method machinery_extent --snapshot-date 2026-07-23 \
  --k 510 --threshold 0.05 --inflation 1.5 --measure jaccard \
  --notes "incumbent; spans are an annotation-depth proxy, NOT boundaries"

# 2. the boundary-evidenced element set + its captain-keyed evidence
python3 "$AUX" load-boundary --db "$DB" \
  --boundary-elements "$I/results_2026-08-12/boundary_elements.tsv" \
  --ome2species "$I/ome2species_master.tsv" --element-set boundary_aug12 \
  --snapshot-date 2026-08-12 --set-notes "relocate/insert boundary evidence"

# 3. captain -> haplotype, by COORDINATE OVERLAP across the two sets (never an id join:
#    element_id encodes ome_contig_START and the two sets place the same locus differently)
python3 "$AUX" link --db "$DB" --assignment k510_j005_i15 --captain-set boundary_aug12

python3 "$AUX" report --db "$DB" | head -20
