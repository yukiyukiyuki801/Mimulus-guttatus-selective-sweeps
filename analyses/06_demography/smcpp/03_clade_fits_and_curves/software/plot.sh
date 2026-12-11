#!/bin/bash
set -euo pipefail
base=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
source "$base/selection_scans/clues2_north_fst_trajectories_20261107/software/R_environment.sh"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec Rscript "$base/smcpp_runs/smcpp_hierarchical_subsampled_20261117/software/plot_comparisons.R" "$1"
