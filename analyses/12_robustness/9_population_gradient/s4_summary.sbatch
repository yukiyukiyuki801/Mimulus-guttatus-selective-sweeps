#!/bin/bash
#SBATCH --job-name=p55_sum
#SBATCH --partition=day,ycga,scavenge
#SBATCH --account=coughlan
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208/logs/summary_%j.out
# s4 summary, s5 lineage control, t4 current-rule retabulation, t4b lineage control
set -euo pipefail
PY=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python
$PY -I /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208/software/s4_summarize.py
$PY -I /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208/software/t4_current_rules.py
module load R/4.4.1-foss-2022b
Rscript /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208/software/s5_lineage_control.R
Rscript /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208/software/t4b_lineage_control.R
touch /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208/results/summary_done
