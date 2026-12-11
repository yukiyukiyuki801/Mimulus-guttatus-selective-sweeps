#!/bin/bash
#SBATCH -p ycga,week
#SBATCH -c 1 --mem=16G -t 12:00:00 -J refugia_common
#SBATCH -o logs/common_%j.out
# choose ONE MaxEnt setting for North, South and merged, then refit all three with it and draw refugium maps
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/climate_paleo_20261201
~/miniconda3/bin/python select_common.py
T=$(awk -F'\t' 'NR==2{print $1}' refugia/common_setting.tsv)
module load R/4.2.0-foss-2020b
for S in northern southern; do REF_THIN=$T R_LIBS=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/enm/Rlib Rscript refugia_fit_best.R $S; done
