#!/bin/bash
#SBATCH --job-name=selfsens_div
#SBATCH --account=coughlan
#SBATCH --partition=day,ycga,week
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=12:00:00
#SBATCH --array=1-14
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/selfing_sensitivity_diversity_roh_20261204/logs/div_%A_%a.out
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/selfing_sensitivity_diversity_roh_20261204
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/window_stats_25kb_callable30_20261108/software/runtime_env/bin/python software/02_diversity_subsets.py $SLURM_ARRAY_TASK_ID
