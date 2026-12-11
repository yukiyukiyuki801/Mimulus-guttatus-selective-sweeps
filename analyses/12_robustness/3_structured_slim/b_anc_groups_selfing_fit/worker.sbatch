#!/bin/bash
#SBATCH --job-name=nsf_grid
#SBATCH --partition=day,ycga,scavenge,week,ycga_long
#SBATCH --account=coughlan
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=23:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/neutral_structure_selfing_fit_20261118/logs/grid_%a.log
# Separate joint structure x selfing neutral grid; worker/observation code copied unchanged except selfing override.
set -euo pipefail
module load Java
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
exec /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/neutral_structure_selfing_fit_20261118/software/worker.py" "$SLURM_ARRAY_TASK_ID"
