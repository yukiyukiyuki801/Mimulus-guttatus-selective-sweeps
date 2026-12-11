#!/usr/bin/env bash
#SBATCH --job-name=spintro_chunk
#SBATCH --partition=priority
#SBATCH --account=prio_coughlan
#SBATCH --qos=prio_coughlan
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --array=1-344
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113/logs/chunk_%A_%a.out
# species-level introgression, per-1-Mb chunk extraction/merge/polarization.
set -euo pipefail
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113
read C REG < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $R/design/chunks.tsv)
[[ -s $R/work/chunks/$C.npz ]] && { echo done $C; exit 0; }
export TMPDIR=${TMPDIR:-$R/work/tmp}; mkdir -p $TMPDIR
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python $R/software/s4_chunk.py $C $REG
