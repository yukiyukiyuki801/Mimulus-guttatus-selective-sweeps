#!/bin/bash
#SBATCH -p day,ycga,scavenge
#SBATCH --requeue --open-mode=append
#SBATCH -c 1 --mem=24G -t 12:00:00 -J tp_ns_all
#SBATCH -o logs/noshift_all_%A_%a.out
# no-shift (S = 0) drift controls for every Tier 1 setting.
# One task = (onset, clade, sigma, replicate). Runs S = 0 only from existing pre-shift states (state2_<founder>.trees) that are
# >= 15 min old, so it never writes a checkpoint another job is producing. Founders without a ready state are skipped (rerun later).
# Outputs: results_noshift/ (8k onset, work/) and results_noshift_Ton20000/ (20k onset, work_Ton20000/). Resumable: done reps are skipped.
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/polygenic_twopop_fsc_20261129
read ON C S R < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" design/jobs_noshift.txt)
if [ "$ON" = 8000 ]; then WT=""; else WT="_Ton20000"; fi
W=work${WT}/${C}_s${S}_r$(printf %03d $R)
F=""; for fo in none weak fit strong; do
  st=$W/state2_$fo.trees
  if [ -f "$st" ] && [ -f "$W/state1.trees" ] && [ -n "$(find "$st" -mmin +15)" ]; then F="$F,$fo"; fi
done; F=${F#,}
echo "$(date) task $SLURM_ARRAY_TASK_ID onset=$ON $C sigma=$S rep=$R founders=[$F]"
[ -z "$F" ] && { echo "no ready pre-shift state; skipped"; exit 0; }
TP_TON=$ON TP_TEST=_noshift${WT} TP_WORK_TEST=$WT TP_FOUNDERS=$F TP_SHIFTS=0:eq \
  /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python -u software/run_branch.py $C $S $R
