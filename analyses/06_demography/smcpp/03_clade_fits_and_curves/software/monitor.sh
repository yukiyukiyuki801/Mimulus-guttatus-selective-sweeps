#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/coast_demography_env/bin/python /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/smcpp_runs/smcpp_hierarchical_subsampled_20261117/software/controller.py monitor
