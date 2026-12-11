#!/bin/bash
#SBATCH --job-name=coastanc_moments_multistart
#SBATCH --partition=day,ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=4:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
set -euo pipefail
export CH4_BASE=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/coast_demography_env/bin/python -I -B /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/coast_anc_singlepop_moments_stability_20261109/software/controller.py worker multistart "$SLURM_ARRAY_TASK_ID"
