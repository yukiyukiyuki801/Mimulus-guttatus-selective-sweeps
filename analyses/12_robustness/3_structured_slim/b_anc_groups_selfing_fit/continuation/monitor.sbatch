#!/bin/bash
#SBATCH --job-name=nsr_monitor
#SBATCH --partition=day,ycga,week,ycga_long
#SBATCH --account=coughlan
#SBATCH --qos=normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=23:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/neutral_structure_selfing_fit_20261118/continuation_20261119/logs/monitor_%j.log
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/neutral_structure_selfing_fit_20261118/continuation_20261119/software/controller.py
