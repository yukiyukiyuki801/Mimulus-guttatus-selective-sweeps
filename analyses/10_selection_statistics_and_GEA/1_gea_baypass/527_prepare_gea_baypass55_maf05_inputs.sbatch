#!/usr/bin/env bash
#SBATCH --job-name=gea55_m05prep
#SBATCH --partition=ycga
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --output=scripts/logs/gea55_m05prep_%j.out
#SBATCH --error=scripts/logs/gea55_m05prep_%j.err

set -euo pipefail

BASE=${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}
WORK=${WORK:-${BASE}/gea_baypass_55pop_maf05_is}
PREFIX=${PREFIX:-gea55_genomewide_filtered_snps_maf05}

cd "${BASE}"
mkdir -p scripts/logs "${WORK}"

python3 scripts/526_prepare_gea_baypass55_maf05_inputs.py \
  --source-dir "${BASE}/gea_baypass_55pop_genomewide_filtered_snps/baypass_inputs" \
  --source-prefix gea55_genomewide_filtered_snps \
  --work-dir "${WORK}" \
  --prefix "${PREFIX}" \
  --maf 0.05 \
  --chunk-size 5000
