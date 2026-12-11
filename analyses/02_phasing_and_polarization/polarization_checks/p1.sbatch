#!/bin/bash
#SBATCH --job-name=hs_p1
#SBATCH --partition=priority --account=prio_coughlan --qos=prio_coughlan
#SBATCH --array=0-41 --cpus-per-task=1 --mem=16G --time=6:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/logs/p1_%a.log
P=(north coast south); i=$SLURM_ARRAY_TASK_ID; c=$(printf "Chr_%02d" $((i % 14 + 1)))
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/software/p1_porch_vs_tilingii_polarization.py ${P[$((i / 14))]} $c
