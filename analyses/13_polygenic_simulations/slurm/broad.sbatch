#!/bin/bash
#SBATCH -p ycga,week
#SBATCH -c 1 --mem=24G -t 2-00:00:00 -J tp_broad
#SBATCH -o logs/broad_%A_%a.out
# broadened shift grid: derived shift S in {2,5,10,20} SD x ancestral/derived ratio in {0.2,0.5,1,1.5,2,3,5}; fitted founder; step and gradual
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/polygenic_twopop_fsc_20261129
read C S R < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" ${LIST})
PY=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python
export TP_FOUNDERS=fit TP_SHIFTS=2:a0.2,2:a0.5,2:a1,2:a1.5,2:a2,2:a3,2:a5,5:a0.2,5:a0.5,5:a1,5:a1.5,5:a2,5:a3,5:a5,10:a0.2,10:a0.5,10:a1,10:a1.5,10:a2,10:a3,10:a5,20:a0.2,20:a0.5,20:a1,20:a1.5,20:a2,20:a3,20:a5
TP_GRADUAL= $PY -u software/run_branch.py $C $S $R
TP_GRADUAL=1 $PY -u software/run_branch.py $C $S $R
