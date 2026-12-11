#!/bin/bash
#SBATCH -J feems662_cv -p day,ycga -A coughlan -c 4 --mem 48G -t 24:00:00 -o logs/cv_%A_%a.out
set -euo pipefail
source /home/ps2327/miniconda3/etc/profile.d/conda.sh; conda activate /home/ps2327/miniconda3/envs/feems_e
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/population_structure/feems_662_cv_20261208/software
python feems_cv_folds.py $SLURM_ARRAY_TASK_ID 2
