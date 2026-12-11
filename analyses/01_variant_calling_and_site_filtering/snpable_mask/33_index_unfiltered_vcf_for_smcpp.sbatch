#!/bin/bash
#SBATCH --job-name=smcpp_vcfidx
#SBATCH --partition=day
#SBATCH --time=1-00:00:00
#SBATCH --cpus-per-task=30
#SBATCH --mem=64G
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/%x_%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/%x_%j.err

set -euo pipefail

module purge
module load BCFtools/1.21-GCC-12.2.0

BASE=/home/ps2327/ycga_work/mimulus/ch4
OUT=${BASE}/smcpp_runs/smcpp_final/vcf
INPUT=${BASE}/hutchinson_unfiltered.vcf.gz
LOCAL=${OUT}/hutchinson_unfiltered.vcf.gz
THREADS=${SLURM_CPUS_PER_TASK:-30}

mkdir -p "${OUT}" "${BASE}/scripts/logs"
ln -sf "${INPUT}" "${LOCAL}"

if [[ ! -s "${LOCAL}.csi" && ! -s "${LOCAL}.tbi" ]]; then
  bcftools index --threads "${THREADS}" --csi -f "${LOCAL}"
fi

bcftools view -h "${LOCAL}" | grep '^##contig' > "${OUT}/hutchinson_unfiltered.contigs.txt"
bcftools query -l "${LOCAL}" > "${OUT}/hutchinson_unfiltered.samples.txt"

echo "Indexed VCF ready: ${LOCAL}"
