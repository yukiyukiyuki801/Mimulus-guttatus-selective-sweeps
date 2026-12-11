#!/bin/bash
#SBATCH -p ycga,day -A coughlan -c 1 --mem=8G -t 6:00:00 -J rob_c1 -o /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/robustness_current_rules_20261205/results/c1_current_%j.log
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/diploshic_env/bin/python /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/robustness_current_rules_20261205/software/c1_current.py
