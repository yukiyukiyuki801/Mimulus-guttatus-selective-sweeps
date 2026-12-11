#!/bin/bash
#SBATCH --job-name=sf2_chromosome_scans
#SBATCH --partition=day,ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
set -euo pipefail
export CH4_BASE=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$CH4_BASE"
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_candidate_env/bin/python -I -B /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/sweepfinder2_six_groups_20261026/software/865_sweepfinder2_scan_worker.py "$SLURM_ARRAY_TASK_ID"
