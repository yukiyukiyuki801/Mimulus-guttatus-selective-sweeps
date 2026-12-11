#!/bin/bash
#SBATCH --job-name=hs_p2
#SBATCH --partition=priority --account=prio_coughlan --qos=prio_coughlan
#SBATCH --array=1-14 --cpus-per-task=1 --mem=32G --time=24:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/logs/p2_%a.log
# P2: est-sfs A (Porch only, user's config) and B (tilingii + Porch), per chromosome and ingroup-size stratum.
set -euo pipefail
ROOT=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4; W=$ROOT/selection_scans/hardsoft_colonization_hypotheses_20261112
CH=$(printf "Chr_%02d" $SLURM_ARRAY_TASK_ID)
ls $W/work/p2/$CH.n*.sites.tsv >/dev/null 2>&1 || $ROOT/tools/slim_origin_env/bin/python $W/software/p2_estsfs_prepare.py $CH  # resume: skip prep if inputs exist
module load GSL/2.8-GCC-13.3.0
EST=$ROOT/tools/est-sfs-release-2.04/est-sfs
D=$W/work/p2; printf 'n_outgroup 1\nmodel 2\nnrandom 10\n' > $D/cfgA.txt; printf 'n_outgroup 2\nmodel 2\nnrandom 10\n' > $D/cfgB.txt
for inp in $D/$CH.n*.A.txt; do
  b=${inp%.A.txt}
  for v in A B; do
    [ -s $b.$v.panc ] && grep -q . $b.$v.panc && continue  # resume: stratum already done
    printf '%s\n' "$((7300000 + SLURM_ARRAY_TASK_ID))" > $b.$v.seed
    $EST $D/cfg$v.txt $b.$v.txt $b.$v.seed $b.$v.sfs $b.$v.panc > $b.$v.log 2>&1 || echo "estsfs failed $b $v"
  done
done
