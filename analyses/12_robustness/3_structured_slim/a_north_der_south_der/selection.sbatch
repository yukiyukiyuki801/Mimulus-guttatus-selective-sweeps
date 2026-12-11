#!/bin/bash
#SBATCH --job-name=ch4_GHsweeps
#SBATCH --partition=day,ycga,scavenge
#SBATCH --account=coughlan
#SBATCH --qos=normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=23:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
set -euo pipefail
module load Java
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/slim_six_groups_GH_structure_Q20_20261117/software/selection_worker.py "$SLURM_ARRAY_TASK_ID"
