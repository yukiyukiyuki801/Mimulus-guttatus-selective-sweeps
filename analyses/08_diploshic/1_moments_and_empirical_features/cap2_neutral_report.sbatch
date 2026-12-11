#!/bin/bash
#SBATCH --job-name=dshic_lit_cap2_neutral_report
#SBATCH --partition=day,ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=04:00:00
set -euo pipefail
export CH4_BASE=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export DSHIC_LITERATURE_TIMEOUT=14100
cd "$CH4_BASE"
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/diploshic_env/bin/python -I -B /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/diploshic_literature_priors_20261030/groups/north_der_node968/software/942_diploshic_literature_selection.py report north_der_node968
