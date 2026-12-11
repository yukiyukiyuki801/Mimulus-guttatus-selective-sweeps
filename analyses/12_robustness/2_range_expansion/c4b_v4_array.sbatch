#!/bin/bash
#SBATCH --job-name=hs_c4bv4
#SBATCH --partition=priority
#SBATCH --account=prio_coughlan
#SBATCH --qos=prio_coughlan
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=72:00:00
#SBATCH --array=1-750
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/work/c4b/logs/v4_%A_%a.out
# C4b v4 (calibrated, native selfing, Q=20), all three regions. Per region 250 tasks:
# 100 B (2 accepted each), 100 C (2 accepted each), 50 N (2 each). Region order north, south, coast.
set -euo pipefail
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/work/c4b
T=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools; S=../../software
i=$((SLURM_ARRAY_TASK_ID - 1)); r=$(( i / 250 )); k=$(( i % 250 ))
reg=$(echo north south coast | cut -d' ' -f$((r+1)))
if (( k < 100 )); then sc=B; t=$((k+1)); elif (( k < 200 )); then sc=C; t=$((k-99)); else sc=N; t=$((k-199)); fi
p="${reg}_t$(printf %03d $t)_a*.npz"
$T/slim_origin_env/bin/python -W ignore $S/c4b_v4_slim.py $sc $reg $t 2 25
if ls ${sc}4/$p >/dev/null 2>&1; then
  $T/diploshic_env/bin/python -I $S/c4b_features_classify.py ${sc}4 "$p"
  [ $sc = N ] && $T/diploshic_env/bin/python -I $S/c4b_neutral_adequacy.py sim N4 "$p"
fi
exit 0
