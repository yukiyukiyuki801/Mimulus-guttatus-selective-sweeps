#!/usr/bin/env bash
#SBATCH --job-name=smc6_varmask
#SBATCH --partition=ycga
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=12
#SBATCH --mem=96G
#SBATCH --array=1-14%4
#SBATCH --output=scripts/logs/%x_%A_%a.out
#SBATCH --error=scripts/logs/%x_%A_%a.err

set -euo pipefail

module purge
module load BCFtools/1.21-GCC-12.2.0

BASE=${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}
OUT=${OUT:-${BASE}/smcpp_runs/smcpp_six_focal_variant_mask}
INPUT=${INPUT:-${BASE}/smcpp_runs/smcpp_final/vcf/hutchinson_unfiltered.vcf.gz}
SNPABLE_MASK=${SNPABLE_MASK:-${BASE}/smcpp_runs/smcpp_final/mask/Mimulus_guttatus_var_IM62_v3.snpable_k80.missing.sorted.merged.bed.gz}
CONTIGS_TXT=${CONTIGS_TXT:-${BASE}/smcpp_runs/smcpp_final/vcf/hutchinson_unfiltered.contigs.txt}
SELECTED=${SELECTED:-${BASE}/selection_scans/six_focal_groups/samples/final_six_focal_groups.samples.txt}
THREADS=${SLURM_CPUS_PER_TASK:-12}
CONTIGS=(Chr_01 Chr_02 Chr_03 Chr_04 Chr_05 Chr_06 Chr_07 Chr_08 Chr_09 Chr_10 Chr_11 Chr_12 Chr_13 Chr_14)
CHR=${CONTIGS[$((SLURM_ARRAY_TASK_ID - 1))]}

mkdir -p "${OUT}"/{vcf/by_chr,mask/by_chr,tmp/by_chr,summary} "${BASE}/scripts/logs"

[[ -s "${SELECTED}" ]] || { echo "Missing selected sample list: ${SELECTED}" >&2; exit 1; }
[[ "$(wc -l < "${SELECTED}")" -eq 131 ]] || {
  echo "Expected 131 selected samples in ${SELECTED}" >&2
  exit 1
}
[[ -s "${INPUT}" && ( -s "${INPUT}.csi" || -s "${INPUT}.tbi" ) ]] || {
  echo "Missing indexed input VCF: ${INPUT}" >&2
  exit 1
}
[[ -s "${SNPABLE_MASK}" && -s "${SNPABLE_MASK}.tbi" ]] || {
  echo "Missing indexed SNPable mask: ${SNPABLE_MASK}" >&2
  exit 1
}

CHR_LEN=$(awk -v chr="${CHR}" '
  $0 ~ "^##contig=<ID=" chr "," {
    sub(".*length=", "", $0); sub(">.*", "", $0); print $0
  }' "${CONTIGS_TXT}")
[[ "${CHR_LEN}" =~ ^[0-9]+$ ]] || { echo "Could not get length for ${CHR}" >&2; exit 1; }

PREFIX=${OUT}/tmp/by_chr/six_focal.${CHR}
RAW=${PREFIX}.dp_masked.bcf
TAG=${PREFIX}.dp_masked.tags.bcf
METRICS=${PREFIX}.metrics.tsv
SNPABLE_CHR=${PREFIX}.snpable_missing.bed
FAILED_VARIANT_BED=${PREFIX}.failed_variant_like.bed
FAILED_VARIANT_MERGED=${PREFIX}.failed_variant_like.merged.bed
MASK_BED=${OUT}/mask/by_chr/six_focal.${CHR}.snpable_plus_failed_variants.mask.bed
MASK_GZ=${MASK_BED}.gz
VARIANT_REGIONS=${PREFIX}.variant.pass.regions.tsv
FINAL_VCF=${OUT}/vcf/by_chr/six_focal.${CHR}.variant_only.no_maf.vcf.gz
SUMMARY=${OUT}/summary/six_focal.${CHR}.variant_mask.summary.tsv

rm -f "${RAW}" "${RAW}.csi" "${TAG}" "${TAG}.csi" "${METRICS}" \
  "${SNPABLE_CHR}" "${FAILED_VARIANT_BED}" "${FAILED_VARIANT_MERGED}" "${VARIANT_REGIONS}" \
  "${FINAL_VCF}" "${FINAL_VCF}.csi" "${FINAL_VCF}.tbi" \
  "${MASK_BED}" "${MASK_GZ}" "${MASK_GZ}.tbi"

bcftools view --threads "${THREADS}" -S "${SELECTED}" -r "${CHR}" -Ou "${INPUT}" |
  bcftools filter --threads "${THREADS}" -S . -e 'FMT/DP<3' -Ob -o "${RAW}"
bcftools index --threads "${THREADS}" -f "${RAW}"

bcftools +fill-tags "${RAW}" --threads "${THREADS}" -Ob -o "${TAG}" -- -t F_MISSING
bcftools index --threads "${THREADS}" -f "${TAG}"

bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/F_MISSING[\t%DP]\n' \
  "${TAG}" > "${METRICS}"

awk 'BEGIN{FS=OFS="\t"}
{
  chrom=$1; pos=$2; ref=$3; alt=$4; qual=$5; miss=$6;
  single_snp=(length(ref)==1 && ref~/^[ACGTN]$/ && alt!~/,/ &&
              length(alt)==1 && alt~/^[ACGTN]$/);
  variant_like=(alt!=".");
  sum=0; n=0;
  for(i=7;i<=NF;i++) {
    if($i!="." && $i!="") {
      sum += $i;
      n++;
    }
  }
  mean=(n>0 ? sum/n : -1);
  pass_snp=(single_snp && qual>=30 && miss<=0.50 && mean>=5 && mean<=20);
  if(pass_snp) {
    print chrom, pos, pos >> variant_regions;
  }
  if(variant_like && !pass_snp) {
    print chrom, pos-1, pos >> failed_variant_bed;
  }
}' variant_regions="${VARIANT_REGIONS}" failed_variant_bed="${FAILED_VARIANT_BED}" "${METRICS}"

[[ -s "${VARIANT_REGIONS}" ]] || { echo "No passing variant sites for ${CHR}" >&2; exit 1; }

tabix -h "${SNPABLE_MASK}" "${CHR}" | awk 'BEGIN{OFS="\t"} $1 !~ /^#/ {print $1,$2,$3}' > "${SNPABLE_CHR}"
if [[ -s "${FAILED_VARIANT_BED}" ]]; then
  sort -k1,1 -k2,2n "${FAILED_VARIANT_BED}" |
    awk 'BEGIN{OFS="\t"} NR==1{c=$1;s=$2;e=$3;next}
         $1==c && $2<=e {if($3>e)e=$3; next}
         {print c,s,e; c=$1; s=$2; e=$3}
         END{if(NR>0) print c,s,e}' > "${FAILED_VARIANT_MERGED}"
else
  : > "${FAILED_VARIANT_MERGED}"
fi
cat "${SNPABLE_CHR}" "${FAILED_VARIANT_MERGED}" | sort -k1,1 -k2,2n |
  awk 'BEGIN{OFS="\t"} NR==1{c=$1;s=$2;e=$3;next}
       $1==c && $2<=e {if($3>e)e=$3; next}
       {print c,s,e; c=$1; s=$2; e=$3}
       END{if(NR>0) print c,s,e}' > "${MASK_BED}"
bgzip -f "${MASK_BED}"
tabix -f -p bed "${MASK_GZ}"

bcftools view --threads "${THREADS}" -R "${VARIANT_REGIONS}" -Oz -o "${FINAL_VCF}" "${TAG}"
bcftools index --threads "${THREADS}" -f "${FINAL_VCF}"

records=$(bcftools index -n "${FINAL_VCF}")
samples=$(bcftools query -l "${FINAL_VCF}" | wc -l)
masked_bp=$(zcat "${MASK_GZ}" | awk '{s += $3 - $2} END{print s+0}')
failed_variant_bp=$(awk '{s += $3 - $2} END{print s+0}' "${FAILED_VARIANT_MERGED}")
assumed_callable_bp=$((CHR_LEN - masked_bp))
{
  echo -e "source_vcf\t${INPUT}"
  echo -e "variant_vcf\t${FINAL_VCF}"
  echo -e "smcpp_mask\t${MASK_GZ}"
  echo -e "chromosome\t${CHR}"
  echo -e "chromosome_length_bp\t${CHR_LEN}"
  echo -e "samples\t${samples}"
  echo -e "variant_records\t${records}"
  echo -e "total_masked_bp_snpable_plus_failed_variants\t${masked_bp}"
  echo -e "failed_variant_like_masked_bp\t${failed_variant_bp}"
  echo -e "assumed_callable_bp_chrom_length_minus_total_mask\t${assumed_callable_bp}"
  echo -e "filters\t131 final six focal samples; GT DP<3 masked before variant missingness; final VCF contains only biallelic SNPs with QUAL>=30, F_MISSING<=0.50, and 5<=meanDP<=20; invariant records are not output because the source all-sites VCF has too few invariant records; variant-like source records that fail SNP/depth/missingness filters are added to the SMC++ exclusion mask so they are not treated as invariant; absent VCF sites outside the SNPable/failed-variant mask are treated as invariant by SMC++; no MAF; no LD pruning; no four-fold restriction"
} > "${SUMMARY}"

[[ "${samples}" -eq 131 ]] || { echo "Expected 131 samples, got ${samples}" >&2; exit 1; }
[[ "${records}" -gt 0 ]] || { echo "No variant records in ${FINAL_VCF}" >&2; exit 1; }

rm -f "${RAW}" "${RAW}.csi" "${TAG}" "${TAG}.csi" "${METRICS}" \
  "${SNPABLE_CHR}" "${FAILED_VARIANT_BED}" "${FAILED_VARIANT_MERGED}" "${VARIANT_REGIONS}"

echo "Completed ${CHR}: ${records} variants; assumed_callable_bp=${assumed_callable_bp}; masked_bp=${masked_bp}; failed_variant_bp=${failed_variant_bp}"
