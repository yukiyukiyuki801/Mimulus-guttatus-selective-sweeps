#!/bin/bash
#SBATCH --job-name=p55_pred
#SBATCH --partition=day,ycga,scavenge
#SBATCH --account=coughlan
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208/logs/pred_%A_%a.out
# predictions with both classifiers of each clade, per chromosome (array index = chromosome)
set -euo pipefail
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/diploshic_env/bin/python -I /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208/software/s3_predict.py Chr_$(printf %02d $SLURM_ARRAY_TASK_ID)
