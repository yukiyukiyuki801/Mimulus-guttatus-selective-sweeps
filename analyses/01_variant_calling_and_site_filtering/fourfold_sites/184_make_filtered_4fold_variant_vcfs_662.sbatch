#!/usr/bin/env bash
#SBATCH --job-name=var4f662
#SBATCH --partition=ycga
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=scripts/logs/%x_%j.out
#SBATCH --error=scripts/logs/%x_%j.err

set -euo pipefail

module purge
module load BCFtools/1.21-GCC-12.2.0

BASE=${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}
IN=${IN:-${BASE}/diversity_4fold_callable_no_maf_662_corrected/vcf/guttatus_662.fourfold.callable.no_maf.merged.vcf.gz}
OUTDIR=${OUTDIR:-${BASE}/diversity_4fold_callable_no_maf_662_corrected/vcf}
THREADS=${SLURM_CPUS_PER_TASK:-8}
MAF_MIN=${MAF_MIN:-0.05}

mkdir -p "${OUTDIR}" "${BASE}/scripts/logs"

if [[ ! -s "${IN}" || ( ! -s "${IN}.csi" && ! -s "${IN}.tbi" ) ]]; then
  echo "Missing indexed filtered all-site 4-fold VCF: ${IN}" >&2
  exit 1
fi

NO_MAF=${OUTDIR}/guttatus_662.fourfold.callable.variant.no_maf.vcf.gz
MAF_TAGGED=${OUTDIR}/guttatus_662.fourfold.callable.variant.no_maf.maf_tags.bcf
WITH_MAF=${OUTDIR}/guttatus_662.fourfold.callable.variant.maf${MAF_MIN}.vcf.gz
SUMMARY=${OUTDIR}/guttatus_662.fourfold.callable.variant_vcfs.summary.tsv

bcftools view \
  --threads "${THREADS}" \
  -m2 -M2 -v snps \
  -Oz \
  -o "${NO_MAF}" \
  "${IN}"
bcftools index --threads "${THREADS}" -f "${NO_MAF}"

bcftools +fill-tags "${NO_MAF}" \
  --threads "${THREADS}" \
  -Ob \
  -o "${MAF_TAGGED}" \
  -- -t MAF
bcftools index --threads "${THREADS}" -f "${MAF_TAGGED}"

bcftools view \
  --threads "${THREADS}" \
  -i "INFO/MAF>=${MAF_MIN}" \
  -Oz \
  -o "${WITH_MAF}" \
  "${MAF_TAGGED}"
bcftools index --threads "${THREADS}" -f "${WITH_MAF}"

{
  echo -e "vcf_type\tvcf\tsamples\trecords\tfilters"
  echo -e "variant_no_maf\t${NO_MAF}\t$(bcftools query -l "${NO_MAF}" | wc -l)\t$(bcftools index -n "${NO_MAF}")\tcorrected filtered 4-fold callable sites; biallelic SNPs only; no MAF filter"
  echo -e "variant_maf${MAF_MIN}\t${WITH_MAF}\t$(bcftools query -l "${WITH_MAF}" | wc -l)\t$(bcftools index -n "${WITH_MAF}")\tcorrected filtered 4-fold callable sites; biallelic SNPs only; INFO/MAF>=${MAF_MIN}"
  echo -e "source_allsite\t${IN}\t$(bcftools query -l "${IN}" | wc -l)\t$(bcftools index -n "${IN}")\tvariant+invariant filtered 4-fold all-site source"
} > "${SUMMARY}"

rm -f "${MAF_TAGGED}" "${MAF_TAGGED}.csi"

echo "Filtered 4-fold variant VCFs ready:"
echo "${NO_MAF}"
echo "${WITH_MAF}"
