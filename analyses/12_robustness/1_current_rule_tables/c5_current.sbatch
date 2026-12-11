#!/bin/bash
#SBATCH -p ycga,day -A coughlan -c 4 --mem=32G -t 4:00:00 -J rob_c5 -o /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/robustness_current_rules_20261205/results/c5_current_%j.log
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/diploshic_env/bin/python /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/robustness_current_rules_20261205/software/c5_current.py
