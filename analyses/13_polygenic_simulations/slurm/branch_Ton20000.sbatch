#!/bin/bash
#SBATCH -p ycga,week
#SBATCH -c 1 --mem=24G -t 2-00:00:00 -J tp_lgm
#SBATCH -o logs/lgm_%A_%a.out
# one task = one (clade, sigma, replicate): shared burn-in + pre-shift history, then all 4 founder x 6 shift settings; resumable
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/polygenic_twopop_fsc_20261129
read C S R < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" design/jobs_Ton20000.txt)
TP_TON=20000 TP_TEST=_Ton20000 /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python -u software/run_branch.py $C $S $R
