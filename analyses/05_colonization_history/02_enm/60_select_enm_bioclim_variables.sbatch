#!/usr/bin/env bash
#SBATCH --job-name=enm_bio_select
#SBATCH --partition=day
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/enm/logs/%x_%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/enm/logs/%x_%j.err

set -euo pipefail

module load R-bundle-CRAN/2024.06-foss-2022b

ROOT="/home/ps2327/ycga_work/mimulus/ch4"
export ENM_THIN_KM="${ENM_THIN_KM:-10}"
export ENM_COR_CUTOFF="${ENM_COR_CUTOFF:-0.7}"
export ENM_SEED="${ENM_SEED:-20260525}"

Rscript "${ROOT}/scripts/60_select_enm_bioclim_variables.R" "${ROOT}"
