#!/bin/bash
#SBATCH --job-name=p55_monitor
#SBATCH --partition=day,ycga
#SBATCH --account=coughlan
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=23:30:00
#SBATCH --signal=B:USR1@300
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208/logs/monitor_%j.out
# renewing pipeline monitor (resubmits itself shortly before its time limit)
trap 'sbatch /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208/software/monitor.sbatch; exit 0' USR1
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python -I /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208/software/monitor.py &
wait
