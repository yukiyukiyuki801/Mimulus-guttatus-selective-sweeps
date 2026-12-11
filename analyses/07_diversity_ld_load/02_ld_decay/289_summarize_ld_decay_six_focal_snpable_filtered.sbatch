#!/usr/bin/env bash
#SBATCH --job-name=ld6_plot_snpable
#SBATCH --partition=ycga
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=scripts/logs/%x_%j.out
#SBATCH --error=scripts/logs/%x_%j.err

set -euo pipefail
module purge
module load R-bundle-CRAN/2024.06-foss-2022b
BASE=${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}
OUT=${OUT:-${BASE}/selection_scans/ld_decay_six_focal_poplddecay_snpable_filtered}
OUT="${OUT}" Rscript "${BASE}/scripts/280_summarize_ld_decay_six_focal.R"
