#!/usr/bin/env bash
#SBATCH --job-name=ld6_snpable_vcf
#SBATCH --partition=ycga
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --array=1-14%4
#SBATCH --output=scripts/logs/%x_%A_%a.out
#SBATCH --error=scripts/logs/%x_%A_%a.err

set -euo pipefail

module purge
module load BCFtools/1.21-GCC-12.2.0

BASE=${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}
SMCPP_OUT=${SMCPP_OUT:-${BASE}/smcpp_runs/smcpp_six_focal_variant_mask}
OUT=${OUT:-${BASE}/selection_scans/ld_decay_six_focal_poplddecay_snpable_filtered}
THREADS=${SLURM_CPUS_PER_TASK:-4}
CONTIGS=(Chr_01 Chr_02 Chr_03 Chr_04 Chr_05 Chr_06 Chr_07 Chr_08 Chr_09 Chr_10 Chr_11 Chr_12 Chr_13 Chr_14)
CHR=${CONTIGS[$((SLURM_ARRAY_TASK_ID - 1))]}

mkdir -p "${OUT}"/{vcf/by_chr,summary,logs} "${BASE}/scripts/logs"

IN_VCF=${SMCPP_OUT}/vcf/by_chr/six_focal.${CHR}.variant_only.no_maf.vcf.gz
MASK=${SMCPP_OUT}/mask/by_chr/six_focal.${CHR}.snpable_plus_failed_variants.mask.bed.gz
OUT_VCF=${OUT}/vcf/by_chr/six_focal.${CHR}.variant_only.no_maf.snpable_filtered.vcf.gz
SUMMARY=${OUT}/summary/six_focal.${CHR}.snpable_filtered_vcf.summary.tsv

[[ -s "${IN_VCF}" && ( -s "${IN_VCF}.csi" || -s "${IN_VCF}.tbi" ) ]] || {
  echo "Missing indexed input VCF: ${IN_VCF}" >&2
  exit 1
}
[[ -s "${MASK}" && -s "${MASK}.tbi" ]] || {
  echo "Missing indexed mask: ${MASK}" >&2
  exit 1
}

rm -f "${OUT_VCF}" "${OUT_VCF}.csi" "${OUT_VCF}.tbi" "${SUMMARY}"

before=$(bcftools index -n "${IN_VCF}")
bcftools view --threads "${THREADS}" -T ^"${MASK}" -Oz -o "${OUT_VCF}" "${IN_VCF}"
bcftools index --threads "${THREADS}" -f "${OUT_VCF}"
after=$(bcftools index -n "${OUT_VCF}")
samples=$(bcftools query -l "${OUT_VCF}" | wc -l)

{
  echo -e "source_vcf\t${IN_VCF}"
  echo -e "mask_excluded\t${MASK}"
  echo -e "output_vcf\t${OUT_VCF}"
  echo -e "chromosome\t${CHR}"
  echo -e "samples\t${samples}"
  echo -e "variant_records_before_snpable_filter\t${before}"
  echo -e "variant_records_after_snpable_filter\t${after}"
  echo -e "filters\tSix-focal high-quality variant VCF with SNPs overlapping SNPable/mappability plus failed-variant mask excluded; intended for clean LD/recombination prior, not for no-SNPable-hard-mask discovery scans."
} > "${SUMMARY}"

[[ "${samples}" -eq 131 ]] || { echo "Expected 131 samples, got ${samples}" >&2; exit 1; }
[[ "${after}" -gt 0 ]] || { echo "No SNPable-filtered variants for ${CHR}" >&2; exit 1; }

echo "Wrote ${OUT_VCF}: ${after}/${before} variants retained"
