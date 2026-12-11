#!/usr/bin/env bash
set -euo pipefail

BASE=${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}
GROUP_TABLE=${GROUP_TABLE:-${BASE}/iqtree_plus_porch/clade_annotation/selection_full_tree_nodes/final_ancestral_derived_group_maps/final_ancestral_derived_group_descendant_samples.tsv}
OUT=${OUT:-${BASE}/selection_scans/six_focal_groups}

mkdir -p "${OUT}/samples"

POPMAP=${OUT}/samples/final_six_focal_groups.popmap.tsv
SAMPLES=${OUT}/samples/final_six_focal_groups.samples.txt
SUMMARY=${OUT}/samples/final_six_focal_groups.sample_counts.tsv

awk 'BEGIN{FS=OFS="\t"} NR>1 && NF>=12 {print $1, $12}' "${GROUP_TABLE}" > "${POPMAP}"
cut -f1 "${POPMAP}" > "${SAMPLES}"

{
  echo -e "group_id\tn_samples"
  awk 'BEGIN{FS=OFS="\t"} {count[$2]++} END{for (g in count) print g,count[g]}' "${POPMAP}" |
    sort -k1,1
} > "${SUMMARY}"

while read -r group; do
  [[ -n "${group}" ]] || continue
  awk -v g="${group}" 'BEGIN{FS=OFS="\t"} $2==g {print $1}' "${POPMAP}" \
    > "${OUT}/samples/${group}.samples.txt"
done < <(cut -f2 "${POPMAP}" | sort -u)

echo "Wrote ${POPMAP}"
echo "Wrote ${SAMPLES}"
echo "Wrote ${SUMMARY}"
cat "${SUMMARY}"
