#!/usr/bin/env bash
#SBATCH --job-name=hs_b2b4_p55
#SBATCH --partition=ycga,day,week,scavenge
#SBATCH --account=coughlan
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=4:00:00
#SBATCH --array=1-14
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/work/b2b4_pop55/log_%A_%a.out
set -euo pipefail
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/software/b2_b4_gradient_surfing_pop55.py $(printf 'Chr_%02d' $SLURM_ARRAY_TASK_ID)
