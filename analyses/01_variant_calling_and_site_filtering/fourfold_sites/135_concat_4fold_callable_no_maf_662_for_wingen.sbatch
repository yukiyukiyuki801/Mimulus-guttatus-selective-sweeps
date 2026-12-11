#!/usr/bin/env bash
#SBATCH --job-name=concat_div4f
#SBATCH --partition=ycga
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/%x_%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/%x_%j.err

set -euo pipefail

module purge
module load BCFtools/1.21-GCC-12.2.0

BASE=${BASE:-/home/ps2327/ycga_work/mimulus/ch4}
OUT=${OUT:-${BASE}/diversity_4fold_callable_no_maf_662/vcf}
BYCHR=${BYCHR:-${OUT}/by_chr}
THREADS=${SLURM_CPUS_PER_TASK:-8}
LIST=${OUT}/guttatus_662.fourfold.callable.no_maf.by_chr_vcfs.txt
FINAL=${OUT}/guttatus_662.fourfold.callable.no_maf.merged.vcf.gz

mkdir -p "${OUT}" "${BASE}/scripts/logs"
find "${BYCHR}" -maxdepth 1 -name 'guttatus_662.Chr_*.fourfold.callable.no_maf.vcf.gz' | sort > "${LIST}"
if [[ "$(wc -l < "${LIST}")" -ne 14 ]]; then
  echo "Expected 14 by-chromosome VCFs; found $(wc -l < "${LIST}")" >&2
  exit 1
fi

bcftools concat --threads "${THREADS}" -f "${LIST}" -Oz -o "${FINAL}"
bcftools index --threads "${THREADS}" -f "${FINAL}"

{
  echo -e "vcf\t${FINAL}"
  echo -e "samples\t$(bcftools query -l "${FINAL}" | wc -l)"
  echo -e "records\t$(bcftools index -n "${FINAL}")"
  echo -e "variant_records\t$(bcftools view -H "${FINAL}" | awk '$5!="." {n++} END{print n+0}')"
  echo -e "invariant_records\t$(bcftools view -H "${FINAL}" | awk '$5=="." {n++} END{print n+0}')"
  echo -e "source_list\t${LIST}"
} > "${OUT}/guttatus_662.fourfold.callable.no_maf.merged.summary.tsv"

echo "Merged VCF ready: ${FINAL}"
