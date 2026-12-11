#!/bin/bash
#SBATCH --job-name=p55_feat
#SBATCH --partition=day,ycga,scavenge
#SBATCH --account=coughlan
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208/logs/feat_%A_%a.out
# unit features; array index = (chromosome-1)*10 + chunk (10 chunks per chromosome).
# Memory/time are given on the sbatch command line by the monitor (escalated on OOM/timeout).
set -euo pipefail
i=$SLURM_ARRAY_TASK_ID; c=$(( i / 10 + 1 )); k=$(( i % 10 ))
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/diploshic_env/bin/python -I /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208/software/s2_unit_features.py Chr_$(printf %02d $c) $k 10
