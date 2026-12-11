#!/bin/bash
#SBATCH -p ycga,week
#SBATCH -c 1 --mem=16G -t 2-00:00:00 -J refugia_tune
#SBATCH -o logs/tune_%A_%a.out
S=(northern southern merged)
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/climate_paleo_20261201
module load R/4.2.0-foss-2020b
R_LIBS=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/enm/Rlib Rscript refugia_tune_grid.R ${S[$SLURM_ARRAY_TASK_ID]}
