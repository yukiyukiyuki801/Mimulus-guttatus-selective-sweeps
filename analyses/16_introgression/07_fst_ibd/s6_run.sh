#!/bin/bash
#SBATCH --partition=day,ycga
#SBATCH --account=coughlan
#SBATCH --cpus-per-task=2
#SBATCH --mem=128G
#SBATCH --time=12:00:00
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/diploshic_env/bin/python /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ibd_fst_species_20261204/software/s6_ibd_summary.py $1
