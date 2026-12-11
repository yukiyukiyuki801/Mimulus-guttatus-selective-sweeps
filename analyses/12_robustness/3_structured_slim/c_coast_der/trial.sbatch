#!/bin/bash
#SBATCH --requeue
#SBATCH --open-mode=append
set -euo pipefail
module load Java
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/coast_der_fixage100_200_550kb_20261119/software/selection_worker.py "$SLURM_ARRAY_TASK_ID"
