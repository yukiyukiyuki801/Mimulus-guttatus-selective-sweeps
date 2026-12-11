#!/usr/bin/env bash
#SBATCH --job-name=ch4_mix10_best
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/ch4_mix10_best.%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/ch4_mix10_best.%j.err
#SBATCH --time=00:30:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --partition=day

set -euo pipefail

module load Python/3.12.3-GCCcore-13.3.0

BASE="/home/ps2327/ycga_work/mimulus/ch4"
OUTDIR="${BASE}/fastmixture_shared_snps_10rep"
PREFIX="${OUTDIR}/guttatus_4fold_ldpruned_667.10rep"

python "${BASE}/scripts/summarize_fastmixture_best_replicates.py" \
  --log-dir "${OUTDIR}" \
  --out-prefix "${PREFIX}" \
  --expected-reps 10

echo "All replicate CV table: ${PREFIX}.all_replicates.tsv"
echo "Best replicate per K:   ${PREFIX}.best_by_k.tsv"
echo "Done."
