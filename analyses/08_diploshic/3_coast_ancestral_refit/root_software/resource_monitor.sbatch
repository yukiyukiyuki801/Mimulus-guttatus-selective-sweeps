#!/bin/bash
#SBATCH --job-name=dshic_resource_monitor
#SBATCH --partition=day,ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=24:00:00
#SBATCH --requeue
set -euo pipefail
export CH4_BASE=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$CH4_BASE"
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/diploshic_env/bin/python -I -B /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/diploshic_coast_anc_moments_refit_20261110/software/951_diploshic_resource_monitor.py monitor
