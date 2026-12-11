#!/bin/bash
#SBATCH --job-name=dshic_s001_coast_anc_node997_refit_rightsize_reference_report
#SBATCH --nice=0
#SBATCH --partition=day,ycga
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
set -euo pipefail
export CH4_BASE=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
export TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=1 TF_CPP_MIN_LOG_LEVEL=2
export DSHIC_STANDING_TIMEOUT=21600
export DSHIC_MAX_NEW_REPLICATES=0
cd "$CH4_BASE"
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/diploshic_env/bin/python -I -B /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/diploshic_coast_anc_moments_refit_20261110/software/948_diploshic_single_cnn_s001.py reference_report coast_anc_node997
