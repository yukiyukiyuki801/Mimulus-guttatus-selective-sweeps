#!/usr/bin/env bash
#SBATCH --job-name=enm_maxent
#SBATCH --partition=day
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --array=1-18%18
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/enm/logs/%x_%A_%a.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/enm/logs/%x_%A_%a.err

set -euo pipefail

module load R-bundle-CRAN/2024.06-foss-2022b

ROOT="/home/ps2327/ycga_work/mimulus/ch4"
CLADE_LIST="${ROOT}/enm/occurrences_lineage_no_thin/lineage_enm_parallel_clades_min7.txt"
CLADE="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${CLADE_LIST}")"

if [[ -z "${CLADE}" ]]; then
  echo "No clade found for SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}" >&2
  exit 1
fi

export ENM_R_LIB="${ROOT}/enm/Rlib"
export ENM_BACKGROUND_N="${ENM_BACKGROUND_N:-10000}"
export ENM_METHODS="${ENM_METHODS:-maxent}"
export ENM_REPLICATION="${ENM_REPLICATION:-none}"
export ENM_CV_FOLDS="${ENM_CV_FOLDS:-0}"
export ENM_REPLICATES="${ENM_REPLICATES:-1}"
export ENM_SEED="${ENM_SEED:-20260525}"
export ENM_PERIODS="${ENM_PERIODS:-current}"
export ENM_SKIP_PREFLIGHT="${ENM_SKIP_PREFLIGHT:-true}"
export ENM_OCC_FILE="${ROOT}/enm/occurrences_lineage_no_thin/lineage_enm_occurrences_no_thin_min7_samples.csv"
export ENM_MODEL_DIR="${ROOT}/enm/sdm_modeling_lineages_no_thin_current_maxent/by_clade/${CLADE}"
export ENM_PLOT_DIR="${ROOT}/enm/plots_lineages_no_thin_current_maxent/by_clade/${CLADE}"
export ENM_TARGET_CLADES="${CLADE}"

echo "Running single maxent lineage ENM array task ${SLURM_ARRAY_TASK_ID} for ${CLADE}"
Rscript "${ROOT}/scripts/64_run_enm_sdm_models.R" "${ROOT}"
