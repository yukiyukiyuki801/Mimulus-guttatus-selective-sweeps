#!/usr/bin/env bash
#SBATCH --job-name=ch4_mix10
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/ch4_mix10.%A_%a.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/ch4_mix10.%A_%a.err
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --partition=day

set -euo pipefail

module load PLINK/2_avx2_20221024

export PATH="/home/ps2327/miniconda3/bin:${PATH}"

THREADS="${SLURM_CPUS_PER_TASK:-16}"
BASE="/home/ps2327/ycga_work/mimulus/ch4"
OUTDIR="${BASE}/fastmixture_shared_snps_10rep"
SOURCE_PREFIX="${BASE}/fastmixture_shared_snps/guttatus_4fold_ldpruned_667"
PLINK_PREFIX="${OUTDIR}/guttatus_4fold_ldpruned_667"
OUT_PREFIX="${OUTDIR}/guttatus_4fold_ldpruned_667"

SEEDS=(101 202 303 404 505 606 707 808 909 1001)
NSEEDS="${#SEEDS[@]}"

TASK_ID="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}"
ZERO_BASED=$((TASK_ID - 1))
K=$((2 + ZERO_BASED / NSEEDS))
SEED_INDEX=$((ZERO_BASED % NSEEDS))
SEED="${SEEDS[$SEED_INDEX]}"

mkdir -p "${OUTDIR}"

if [[ "${K}" -lt 2 || "${K}" -gt 15 ]]; then
  echo "ERROR: expected mapped K in 2..15, got ${K}" >&2
  exit 1
fi

for ext in bed bim fam; do
  if [[ ! -f "${SOURCE_PREFIX}.${ext}" ]]; then
    echo "ERROR: missing source PLINK file ${SOURCE_PREFIX}.${ext}" >&2
    exit 1
  fi
  if [[ ! -e "${PLINK_PREFIX}.${ext}" ]]; then
    ln -s "${SOURCE_PREFIX}.${ext}" "${PLINK_PREFIX}.${ext}"
  fi
done

FAM_COUNT="$(wc -l < "${PLINK_PREFIX}.fam")"
echo "Samples: ${FAM_COUNT}"
echo "K:       ${K}"
echo "Seed:    ${SEED}"

if [[ "${FAM_COUNT}" -ne 667 ]]; then
  echo "ERROR: expected 667 samples in PLINK fam, found ${FAM_COUNT}" >&2
  exit 1
fi

fastmixture \
  --bfile "${PLINK_PREFIX}" \
  --K "${K}" \
  --threads "${THREADS}" \
  --seed "${SEED}" \
  --cv 5 \
  --out "${OUT_PREFIX}"

echo "Done K=${K}, seed=${SEED}."
