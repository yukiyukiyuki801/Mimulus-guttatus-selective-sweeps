#!/bin/bash
#SBATCH --job-name=hs_c4bA5
#SBATCH --partition=priority
#SBATCH --account=prio_coughlan
#SBATCH --qos=prio_coughlan
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=12:00:00
#SBATCH --array=1-300
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/work/c4b/logs/A5_%A_%a.out
# C4b-A5: widened calibration round; tasks 1-150 North, 151-225 South, 226-300 Coast; 10 reps each
set -euo pipefail
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/work/c4b
T=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools; S=../../software
i=$SLURM_ARRAY_TASK_ID
if (( i <= 150 )); then reg=north; t=$i; elif (( i <= 225 )); then reg=south; t=$((i-150)); else reg=coast; t=$((i-225)); fi
p="${reg}_t$(printf %03d $t)_r*.npz"
$T/slim_origin_env/bin/python $S/c4b_A4_neutral_calibrated.py $reg $t 10 A5
$T/diploshic_env/bin/python -I $S/c4b_features_classify.py A5 "$p"
$T/diploshic_env/bin/python -I $S/c4b_neutral_adequacy.py sim A5 "$p"
