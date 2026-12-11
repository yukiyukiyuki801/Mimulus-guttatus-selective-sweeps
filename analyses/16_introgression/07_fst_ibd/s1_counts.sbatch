#!/bin/bash
#SBATCH --job-name=ibdfst_counts
#SBATCH --partition=day,ycga
#SBATCH --account=coughlan
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=4:00:00
#SBATCH --array=1-14
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ibd_fst_species_20261204/logs/counts_%a.out
module load BCFtools/1.21-GCC-13.3.0
c=$(printf "Chr_%02d" $SLURM_ARRAY_TASK_ID)
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/diploshic_env/bin/python /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ibd_fst_species_20261204/software/s1_group_counts.py $c
