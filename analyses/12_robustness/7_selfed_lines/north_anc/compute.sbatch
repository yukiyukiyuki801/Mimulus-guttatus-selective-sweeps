#!/bin/bash
#SBATCH --job-name=noG2_north_anc
#SBATCH --partition=day,ycga,week
#SBATCH --account=coughlan
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --array=1-14
#SBATCH --output=logs/compute_%A_%a.out
# South ancestral no-G2+ diPloSHIC re-prediction, one chromosome per task.
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/diploshic_noG2plus_north_anc_20261205
export OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
../../tools/diploshic_env/bin/python software/compute.py ${SLURM_ARRAY_TASK_ID}
