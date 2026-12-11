#!/usr/bin/env bash
#SBATCH --job-name=bgb22_dated_fit
#SBATCH --partition=day,ycga
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
set -euo pipefail
base=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
runroot="$base/herodotools/biogeobears_22tips_dated_AD_20261108"
source "$runroot/software/R_environment.sh"
export CH4_BASE_DIR="$base"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$base"
index="$SLURM_ARRAY_TASK_ID"
maximum=$((2 - index / 18))
export BIOGEO_RUN_DIR="$runroot/max$maximum"
models=(DEC DECJ DIVALIKE DIVALIKEJ BAYAREALIKE BAYAREALIKEJ)
model="${models[$((index % 18 / 3))]}"
start=$((index % 3 + 1))
if [[ -s "$BIOGEO_RUN_DIR/runs/$model/start$start/summary.tsv" || -s "$BIOGEO_RUN_DIR/runs/$model/start$start/failure.tsv" ]]; then exit 0; fi
Rscript "$runroot/software/fit_wrapper.R" "$model" "$start"
