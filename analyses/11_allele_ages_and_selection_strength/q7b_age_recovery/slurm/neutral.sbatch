#!/bin/bash
#SBATCH -c 1
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/relate_age_recovery_presplit_20261123
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python software/q7b_neutral.py $PAIR $SLURM_ARRAY_TASK_ID
