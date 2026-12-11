#!/usr/bin/env bash
#SBATCH --job-name=cat4f662c
#SBATCH --partition=ycga
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/%x_%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/%x_%j.err

set -euo pipefail

BASE=${BASE:-/home/ps2327/ycga_work/mimulus/ch4}
export BASE
export OUT="${BASE}/diversity_4fold_callable_no_maf_662_corrected/vcf"
export BYCHR="${OUT}/by_chr"

exec bash "${BASE}/scripts/135_concat_4fold_callable_no_maf_662_for_wingen.sbatch"
