#!/usr/bin/env bash
#SBATCH --job-name=biogeo_m05
#SBATCH --partition=day
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/biogeo_m05_%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/biogeo_m05_%j.err

set -euo pipefail

module load R-bundle-CRAN/2024.06-foss-2022b

export R_LIBS_USER=/vast/palmer/home.mccleary/ps2327/R/4.4.1-foss-2022b
export CH4_BASE_DIR=/home/ps2327/ycga_work/mimulus/ch4
export BIOGEO_HERODOTOOLS_DIR="${CH4_BASE_DIR}/herodotools/lineage_enm_current_maxent_min7_no_thin_grid0d5deg"
export BIOGEO_HERODOTOOLS_PREFIX=lineage_enm_current_maxent_min7_no_thin_grid0d5
export BIOGEO_RANGE_MIN_OCCUPATION=${BIOGEO_RANGE_MIN_OCCUPATION:-0.25}

Rscript /home/ps2327/ycga_work/mimulus/ch4/scripts/108_run_biogeobears_lineage_enm_grid0d5.R
