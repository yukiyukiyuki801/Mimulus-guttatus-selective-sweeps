#!/bin/bash
#SBATCH -J feems662_fit -p day,ycga -A coughlan -c 4 --mem 48G -t 12:00:00 -o logs/combine_%j.out
set -euo pipefail
source /home/ps2327/miniconda3/etc/profile.d/conda.sh; conda activate /home/ps2327/miniconda3/envs/feems_e
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/population_structure/feems_662_cv_20261208/software
python feems_combine_fit.py
