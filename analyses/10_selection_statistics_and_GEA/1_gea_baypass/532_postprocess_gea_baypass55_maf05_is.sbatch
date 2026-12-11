#!/usr/bin/env bash
#SBATCH --job-name=gea55_m05post
#SBATCH --output=scripts/logs/gea55_m05post_%j.out
#SBATCH --error=scripts/logs/gea55_m05post_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=06:00:00
#SBATCH --partition=ycga

set -euo pipefail

BASE=${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}
WORK=${WORK:-${BASE}/gea_baypass_55pop_maf05_is}
PREFIX=${PREFIX:-gea55_genomewide_filtered_snps_maf05}
POD_TAG=${POD_TAG:-POD1k}

cd "${BASE}"
mkdir -p "${WORK}/merged" "${WORK}/pod_thresholds" scripts/logs

python3 scripts/529_merge_gea_baypass55_maf05_is_betai_reg.py \
  --work-dir "${WORK}" \
  --prefix "${PREFIX}" \
  --n-pc 3 \
  --out-dir "${WORK}/merged"

python3 scripts/530_summarize_gea_baypass55_maf05_is_thresholds.py \
  --work-dir "${WORK}" \
  --pod-tag "${POD_TAG}" \
  --out-dir "${WORK}/pod_thresholds"
