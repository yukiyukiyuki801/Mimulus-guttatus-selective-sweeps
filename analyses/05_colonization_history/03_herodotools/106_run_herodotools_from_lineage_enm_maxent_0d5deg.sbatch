#!/usr/bin/env bash
#SBATCH --job-name=herodo_m05deg
#SBATCH --partition=day
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/herodotools/logs/%x_%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/herodotools/logs/%x_%j.err

set -euo pipefail

module load R-bundle-CRAN/2024.06-foss-2022b

ROOT="/home/ps2327/ycga_work/mimulus/ch4"
export R_LIBS_USER="/vast/palmer/home.mccleary/ps2327/R/4.4.1-foss-2022b:${R_LIBS_USER:-}"
export LINEAGE_ENM_MODEL_DIR="${ROOT}/enm/sdm_modeling_lineages_no_thin_current_maxent/combined"
export LINEAGE_ENM_HERODOTOOLS_RES="0.5"
export LINEAGE_ENM_HERODOTOOLS_OUT_DIR="${ROOT}/herodotools/lineage_enm_current_maxent_min7_no_thin_grid0d5deg"
export HERODOTOOLS_MAX_K="${HERODOTOOLS_MAX_K:-12}"
export HERODOTOOLS_SEED="${HERODOTOOLS_SEED:-20260604}"
unset HERODOTOOLS_FORCE_K
unset LINEAGE_ENM_EXCLUDE_CLADES

mkdir -p "${ROOT}/herodotools/logs"

Rscript "${ROOT}/scripts/86_run_herodotools_from_lineage_enm_current.R" "${ROOT}"
