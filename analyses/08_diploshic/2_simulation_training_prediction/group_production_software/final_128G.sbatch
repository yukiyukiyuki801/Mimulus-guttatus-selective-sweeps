#!/bin/bash
#SBATCH --job-name=dshic_s001_north_der_node968_final_128G
#SBATCH --partition=day,ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=24:00:00
set -euo pipefail
export CH4_BASE=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1 TF_CPP_MIN_LOG_LEVEL=2
export DSHIC_STANDING_TIMEOUT=21600
cd "$CH4_BASE"
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/diploshic_env/bin/python -I -B /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/diploshic_single_cnn_s001_20261101/software/948_diploshic_single_cnn_s001.py simulate_final north_der_node968 "$SLURM_ARRAY_TASK_ID"
