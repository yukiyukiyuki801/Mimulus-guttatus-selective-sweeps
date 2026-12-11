#!/bin/bash
#SBATCH --job-name=hs_C5
#SBATCH --partition=priority
#SBATCH --account=prio_coughlan
#SBATCH --qos=prio_coughlan
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --array=1-42
#SBATCH --output=logs/C5_%A_%a.log
# C5 sample-size downsampling (3 groups x 14 chromosomes)
set -euo pipefail
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112
T=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools
GRPS=(north_der_node968 coast_anc_node997 south_anc_node1145_noSCH); KEEP=(18 17 22)
i=$(( (SLURM_ARRAY_TASK_ID-1) / 14 )); task=$(( (SLURM_ARRAY_TASK_ID-1) % 14 + 1 ))
g=${GRPS[$i]}; n=${KEEP[$i]}
$T/slim_origin_env/bin/python -I software/c5_observations.py $g $task work/c5
$T/diploshic_env/bin/python -I software/c5_features.py $g $task $n work/c5
