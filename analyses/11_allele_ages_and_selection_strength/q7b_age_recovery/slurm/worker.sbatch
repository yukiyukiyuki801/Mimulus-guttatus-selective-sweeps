#!/bin/bash
#SBATCH -J q7b
#SBATCH -c 1
#SBATCH -o logs/q7b_%A_%a.log
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/relate_age_recovery_presplit_20261123
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python software/q7b_run.py $SLURM_ARRAY_TASK_ID
