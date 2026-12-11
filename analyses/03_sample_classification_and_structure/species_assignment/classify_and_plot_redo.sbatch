#!/usr/bin/env bash
#SBATCH --job-name=redo939_post
#SBATCH --output=classify_and_plot_redo.%j.out
#SBATCH --error=classify_and_plot_redo.%j.err
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --partition=day
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

module load Python/3.12.3-GCCcore-13.3.0
module load Python-bundle-PyPI/2024.06-GCCcore-13.3.0
export MPLCONFIGDIR=/tmp

python "${SCRIPT_DIR}/plot_fastmixture_k12_consistent.py"
python "${SCRIPT_DIR}/classify_tbd_with_new_rules.py"
python "${SCRIPT_DIR}/plot_fastmixture_k12_consistent.py"
python "${SCRIPT_DIR}/plot_tbd_three_criteria_venn.py"
python "${SCRIPT_DIR}/make_reclassified_annotation_csv.py"

module load R/4.2.0-foss-2020b

Rscript "${SCRIPT_DIR}/plot_tbd_fastmixture_non_guttatus_pca.R"
Rscript "${SCRIPT_DIR}/plot_pca_after_combined_tbd_removal.R"
Rscript "${SCRIPT_DIR}/plot_pca_after_combined_tbd_removal_bivariate.R"

echo "Created reclassification tables, updated annotation CSV, and target plotting outputs."
