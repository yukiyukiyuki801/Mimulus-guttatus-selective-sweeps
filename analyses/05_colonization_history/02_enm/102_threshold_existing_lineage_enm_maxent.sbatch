#!/usr/bin/env bash
#SBATCH --job-name=enm_mthr
#SBATCH --partition=day
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/enm/logs/%x_%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/enm/logs/%x_%j.err

set -euo pipefail

module load R-bundle-CRAN/2024.06-foss-2022b
Rscript /home/ps2327/ycga_work/mimulus/ch4/scripts/101_threshold_existing_lineage_enm_maxent.R /home/ps2327/ycga_work/mimulus/ch4
