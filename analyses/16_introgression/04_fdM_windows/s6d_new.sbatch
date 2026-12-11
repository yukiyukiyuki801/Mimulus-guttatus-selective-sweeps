#!/usr/bin/env bash
#SBATCH --job-name=spintro_fix50new
#SBATCH --partition=priority
#SBATCH --account=prio_coughlan
#SBATCH --qos=prio_coughlan
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --array=1-14
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113/dsuite/logs/fix50new_%A_%a.out
set -euo pipefail
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113/software/s6d_fixed_windows_dsuite.py $(printf 'Chr_%02d' $SLURM_ARRAY_TASK_ID) dinvestigate_window_sizes_new.tsv _new
