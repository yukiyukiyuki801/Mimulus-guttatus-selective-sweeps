#!/usr/bin/env bash
#SBATCH --job-name=salinity_mix
#SBATCH --output=salinity_fastmixture_%A_%a.out
#SBATCH --error=salinity_fastmixture_%A_%a.err
#SBATCH --time=20:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --partition=day
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

ANNOTATION="939_with_population_names_with_adaptive_5_zone.csv"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
SEED=42
WORKDIR="${SCRIPT_DIR}/fastmixture_salinity"
FULL_PREFIX="${WORKDIR}/full_dataset"
GROUPS_FILE="${WORKDIR}/groups.txt"

module load PLINK/2_avx2_20221024
module load Python/3.12.3-GCCcore-13.3.0
module load Python-bundle-PyPI/2024.06-GCCcore-13.3.0
export MPLCONFIGDIR=/tmp

GROUP=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${GROUPS_FILE}")
if [[ -z "${GROUP}" ]]; then
  echo "No group found for array task ${SLURM_ARRAY_TASK_ID}" >&2
  exit 1
fi

KEEPFILE="${WORKDIR}/${GROUP}.keep"
GROUP_DIR="${WORKDIR}/${GROUP}"
RAW_PREFIX="${GROUP_DIR}/${GROUP}.raw"
GROUP_PREFIX="${GROUP_DIR}/${GROUP}"
mkdir -p "${GROUP_DIR}"

plink2 \
  --threads "${THREADS}" \
  --memory 30000 \
  --bfile "${FULL_PREFIX}" \
  --allow-extra-chr \
  --keep "${KEEPFILE}" \
  --geno 0.05 \
  --maf 0.01 \
  --mac 3 \
  --make-bed \
  --out "${RAW_PREFIX}"

plink2 \
  --threads "${THREADS}" \
  --memory 30000 \
  --bfile "${RAW_PREFIX}" \
  --allow-extra-chr \
  --freq \
  --out "${RAW_PREFIX}"

awk 'NR > 1 && $5 != "NA" { if (($5 + 0.0) > 0.01 && ($5 + 0.0) < 0.99) print $2 }' \
  "${RAW_PREFIX}.afreq" > "${GROUP_DIR}/${GROUP}.variant_keep.txt"

plink2 \
  --threads "${THREADS}" \
  --memory 30000 \
  --bfile "${RAW_PREFIX}" \
  --allow-extra-chr \
  --extract "${GROUP_DIR}/${GROUP}.variant_keep.txt" \
  --make-bed \
  --out "${GROUP_PREFIX}"

variant_count=$(wc -l < "${GROUP_DIR}/${GROUP}.variant_keep.txt")
if [[ "${variant_count}" -eq 0 ]]; then
  echo "No variants passed explicit fastmixture filtering for group ${GROUP}" >&2
  exit 1
fi

for K in $(seq 2 12); do
  fastmixture \
    --bfile "${GROUP_PREFIX}" \
    --K "${K}" \
    --threads "${THREADS}" \
    --seed "${SEED}" \
    --cv 5 \
    --out "${GROUP_DIR}/${GROUP}"

  python plot_fastmixture_results.py \
    --qfile "${GROUP_DIR}/${GROUP}.K${K}.s${SEED}.Q" \
    --fam "${GROUP_PREFIX}.fam" \
    --annotation-file "${ANNOTATION}" \
    --title "fastmixture ${GROUP}, K=${K}" \
    --out "${GROUP_DIR}/${GROUP}.K${K}.pdf"
done

python summarize_fastmixture_cv.py \
  --log-dir "${GROUP_DIR}" \
  --out-prefix "${GROUP_DIR}/${GROUP}.cv_summary"

echo "Completed fastmixture for group ${GROUP}"
