#!/usr/bin/env bash
#SBATCH --job-name=gea55_4foidx
#SBATCH --output=scripts/logs/gea55_4foidx_%j.out
#SBATCH --error=scripts/logs/gea55_4foidx_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=4:00:00
#SBATCH --partition=ycga,scavenge

set -euo pipefail

BASE=${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}
WORK=${WORK:-${BASE}/gea_baypass_55pop_genomewide_filtered_snps}
OUTDIR=${OUTDIR:-${WORK}/omega_4fold1M}
PREFIX=${PREFIX:-gea55_baypassIndex_4foldOverlap_1M_omega}
FULL_PREFIX=${FULL_PREFIX:-${WORK}/baypass_inputs/gea55_genomewide_filtered_snps}
FOURFOLD_POSITIONS=${FOURFOLD_POSITIONS:-${BASE}/diversity_4fold_callable_no_maf_662/annotation_derived_4fold/mimulus_v3.degeneracy_col5eq4.fourfold.positions.tsv}
N_SITES=${N_SITES:-1000000}
SEED=${SEED:-20260716}

FULL_GENO=${FULL_PREFIX}.baypass.geno
FULL_MAP=${FULL_PREFIX}.map
FULL_INDEX=${FULL_PREFIX}.snp_index.tsv

POSITIONS_DIR=${OUTDIR}/positions
OUT_INPUT_DIR=${OUTDIR}/baypass_inputs
SELECTED_INDEX=${POSITIONS_DIR}/${PREFIX}.selected_snp_index.tsv
SELECTED_MRK=${POSITIONS_DIR}/${PREFIX}.selected_mrk.tsv
OUT_GENO=${OUT_INPUT_DIR}/${PREFIX}.baypass.geno
OUT_MAP=${OUT_INPUT_DIR}/${PREFIX}.map
OUT_INDEX=${OUT_INPUT_DIR}/${PREFIX}.snp_index.tsv
SUMMARY=${OUTDIR}/${PREFIX}.prep_summary.tsv
TMP_SUMMARY=${OUTDIR}/.${PREFIX}.overlap_count.tmp

cd "${BASE}"
mkdir -p "${POSITIONS_DIR}" "${OUT_INPUT_DIR}" scripts/logs

for path in "${FOURFOLD_POSITIONS}" "${FULL_GENO}" "${FULL_MAP}" "${FULL_INDEX}"; do
  [[ -s "${path}" ]] || { echo "missing input: ${path}" >&2; exit 2; }
done

rm -f "${SELECTED_INDEX}" "${SELECTED_MRK}" "${OUT_GENO}" "${OUT_MAP}" "${OUT_INDEX}" "${SUMMARY}" "${TMP_SUMMARY}"

echo "[INFO] Intersecting full filtered BayPass SNP index with 4-fold positions"
echo "[INFO] Randomly sampling ${N_SITES} overlap SNPs with seed ${SEED}"
awk -v k="${N_SITES}" -v seed="${SEED}" -v count_file="${TMP_SUMMARY}" '
BEGIN {
  srand(seed)
  OFS = "\t"
}
NR == FNR {
  if (FNR == 1 && tolower($1) == "chrom") next
  fourfold[$1 ":" $2] = 1
  next
}
FNR == 1 {
  header = $0
  next
}
(($2 ":" $3) in fourfold) {
  n_overlap++
  if (n_overlap <= k) {
    sample[n_overlap] = $0
  } else {
    i = int(rand() * n_overlap) + 1
    if (i <= k) sample[i] = $0
  }
}
END {
  print "n_overlap_sites\t" n_overlap > count_file
  if (n_overlap < k) {
    print "Only " n_overlap " filtered GEA SNPs overlap 4-fold positions; requested " k > "/dev/stderr"
    exit 3
  }
  print header
  for (i = 1; i <= k; i++) print sample[i]
}
' "${FOURFOLD_POSITIONS}" "${FULL_INDEX}" \
  | awk 'NR==1 {print; next} {print | "sort -k1,1n"}' \
  > "${SELECTED_INDEX}"

awk 'NR > 1 {print $1}' "${SELECTED_INDEX}" > "${SELECTED_MRK}"

echo "[INFO] Extracting selected MRK line numbers from full BayPass geno"
awk 'NR == FNR {keep[$1] = 1; next} FNR in keep {print}' \
  "${SELECTED_MRK}" "${FULL_GENO}" > "${OUT_GENO}"

echo "[INFO] Extracting selected MRK line numbers from full BayPass map"
awk 'NR == FNR {keep[$1] = 1; next} FNR in keep {print}' \
  "${SELECTED_MRK}" "${FULL_MAP}" > "${OUT_MAP}"

cp "${SELECTED_INDEX}" "${OUT_INDEX}"

n_selected=$(wc -l < "${SELECTED_MRK}")
n_geno=$(wc -l < "${OUT_GENO}")
n_map=$(wc -l < "${OUT_MAP}")
n_index_data=$(( $(wc -l < "${OUT_INDEX}") - 1 ))

if [[ "${n_selected}" -ne "${N_SITES}" || "${n_geno}" -ne "${N_SITES}" || "${n_map}" -ne "${N_SITES}" || "${n_index_data}" -ne "${N_SITES}" ]]; then
  echo "line-count validation failed: selected=${n_selected} geno=${n_geno} map=${n_map} index_data=${n_index_data} expected=${N_SITES}" >&2
  exit 4
fi

{
  echo -e "method\ttext_intersection_of_existing_filtered_baypass_snp_index_with_annotation_4fold_positions"
  echo -e "full_baypass_geno\t${FULL_GENO}"
  echo -e "full_baypass_map\t${FULL_MAP}"
  echo -e "full_baypass_snp_index\t${FULL_INDEX}"
  echo -e "fourfold_position_source\t${FOURFOLD_POSITIONS}"
  cat "${TMP_SUMMARY}"
  echo -e "n_sampled_sites\t${N_SITES}"
  echo -e "random_seed\t${SEED}"
  echo -e "selected_mrk\t${SELECTED_MRK}"
  echo -e "selected_snp_index\t${SELECTED_INDEX}"
  echo -e "baypass_geno\t${OUT_GENO}"
  echo -e "baypass_map\t${OUT_MAP}"
  echo -e "baypass_snp_index\t${OUT_INDEX}"
  echo -e "validation_selected_mrk_lines\t${n_selected}"
  echo -e "validation_geno_lines\t${n_geno}"
  echo -e "validation_map_lines\t${n_map}"
  echo -e "validation_index_data_lines\t${n_index_data}"
} > "${SUMMARY}"

rm -f "${TMP_SUMMARY}"

echo "[DONE] 4-fold-overlap omega BayPass input ready: ${OUT_GENO}"
