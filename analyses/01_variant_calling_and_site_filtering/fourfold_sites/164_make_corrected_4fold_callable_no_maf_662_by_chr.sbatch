#!/usr/bin/env bash
#SBATCH --job-name=div4f662c
#SBATCH --partition=ycga
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=30
#SBATCH --mem=160G
#SBATCH --array=1-14
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/%x_%A_%a.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/%x_%A_%a.err

set -euo pipefail

BASE=${BASE:-/home/ps2327/ycga_work/mimulus/ch4}
export BASE
export OUT="${BASE}/diversity_4fold_callable_no_maf_662_corrected"
export FOURFOLD_SITES="${BASE}/diversity_4fold_callable_no_maf_662/annotation_derived_4fold/mimulus_v3.degeneracy_col5eq4.fourfold.positions.tsv"

sbatch_script="${BASE}/scripts/124_make_4fold_callable_no_maf_662_by_chr.sbatch"
exec bash "${sbatch_script}"
