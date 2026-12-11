#!/bin/bash
#SBATCH --job-name=div4f662
#SBATCH --partition=ycga
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=30
#SBATCH --mem=160G
#SBATCH --array=1-14
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/%x_%A_%a.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/%x_%A_%a.err

set -euo pipefail

module purge
module load BCFtools/1.21-GCC-12.2.0
module load R-bundle-CRAN/2024.06-foss-2022b

BASE=${BASE:-/home/ps2327/ycga_work/mimulus/ch4}
OUT=${OUT:-${BASE}/diversity_4fold_callable_no_maf_662}
INPUT=${INPUT:-${BASE}/smcpp_runs/smcpp_final/vcf/hutchinson_unfiltered.vcf.gz}
FOURFOLD_SITES=${FOURFOLD_SITES:-${BASE}/inputs_4fold_ldpruned/sites/fourfold_sites.tsv}
THREADS=${SLURM_CPUS_PER_TASK:-30}
CONTIGS=(Chr_01 Chr_02 Chr_03 Chr_04 Chr_05 Chr_06 Chr_07 Chr_08 Chr_09 Chr_10 Chr_11 Chr_12 Chr_13 Chr_14)
CHR=${CHR:-${CONTIGS[$((SLURM_ARRAY_TASK_ID - 1))]}}

mkdir -p "${OUT}"/{samples,vcf/by_chr,tmp/by_chr,logs} "${BASE}/scripts/logs"

if [[ ! -s "${INPUT}" || ( ! -s "${INPUT}.csi" && ! -s "${INPUT}.tbi" ) ]]; then
  echo "Missing indexed unfiltered VCF: ${INPUT}" >&2
  exit 1
fi
if [[ ! -s "${FOURFOLD_SITES}" ]]; then
  echo "Missing 4-fold site table: ${FOURFOLD_SITES}" >&2
  exit 1
fi

bcftools query -l "${INPUT}" > "${OUT}/samples/hutchinson_unfiltered.samples.txt"
Rscript "${BASE}/scripts/124_make_4fold_callable_no_maf_662_samples.R" "${BASE}" "${OUT}"

SELECTED=${OUT}/samples/guttatus_662.samples.txt
N_SAMPLES=$(wc -l < "${SELECTED}")
if [[ "${N_SAMPLES}" -ne 662 ]]; then
  echo "Expected 662 samples but found ${N_SAMPLES} in ${SELECTED}" >&2
  exit 1
fi

FOURFOLD_REGIONS=${OUT}/tmp/by_chr/${CHR}.fourfold.regions.tsv
RAW_BCF=${OUT}/tmp/by_chr/guttatus_662.${CHR}.fourfold.allsite.dp_masked.bcf
TAG_BCF=${OUT}/tmp/by_chr/guttatus_662.${CHR}.fourfold.allsite.dp_masked.tags.bcf
METRICS=${OUT}/tmp/by_chr/guttatus_662.${CHR}.fourfold.allsite.metrics.tsv
KEEP_REGIONS=${OUT}/tmp/by_chr/guttatus_662.${CHR}.fourfold.callable.no_maf.keep.regions.tsv
FINAL_VCF=${OUT}/vcf/by_chr/guttatus_662.${CHR}.fourfold.callable.no_maf.vcf.gz
SUMMARY=${OUT}/vcf/by_chr/guttatus_662.${CHR}.fourfold.callable.no_maf.summary.tsv

awk -v chr="${CHR}" 'BEGIN{FS=OFS="\t"} $1==chr {print $1,$2,$2}' "${FOURFOLD_SITES}" > "${FOURFOLD_REGIONS}"
N_FOURFOLD=$(wc -l < "${FOURFOLD_REGIONS}")
if [[ "${N_FOURFOLD}" -eq 0 ]]; then
  echo "No 4-fold sites found for ${CHR}" >&2
  exit 1
fi

echo "Processing ${CHR} for ${N_SAMPLES} corrected guttatus samples"
echo "Restricting to ${N_FOURFOLD} 4-fold coordinates"
echo "Masking genotypes with DP<3; invariant sites keep no QUAL filter; SNPs require QUAL>=30; no MAF filter"

bcftools view \
  --threads "${THREADS}" \
  -S "${SELECTED}" \
  -r "${CHR}" \
  -R "${FOURFOLD_REGIONS}" \
  -Ou \
  "${INPUT}" |
bcftools filter \
  --threads "${THREADS}" \
  -S . \
  -e 'FMT/DP<3' \
  -Ob \
  -o "${RAW_BCF}"
bcftools index --threads "${THREADS}" -f "${RAW_BCF}"

bcftools +fill-tags "${RAW_BCF}" \
  --threads "${THREADS}" \
  -Ob \
  -o "${TAG_BCF}" \
  -- -t F_MISSING
bcftools index --threads "${THREADS}" -f "${TAG_BCF}"

bcftools query \
  -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/F_MISSING[\t%DP]\n' \
  "${TAG_BCF}" > "${METRICS}"

awk 'BEGIN{FS=OFS="\t"}
{
  chrom=$1; pos=$2; ref=toupper($3); alt=toupper($4); qual=$5; miss=$6;
  keep_allele = 0; is_invariant = 0; is_snp = 0;
  if (length(ref) == 1 && ref ~ /^[ACGTN]$/) {
    if (alt == ".") {
      keep_allele = 1; is_invariant = 1;
    } else if (alt !~ /,/ && length(alt) == 1 && alt ~ /^[ACGTN]$/) {
      keep_allele = 1; is_snp = 1;
    }
  }
  sum=0; n=0;
  for(i=7;i<=NF;i++){
    if($i!="." && $i!=""){
      sum += $i; n++;
    }
  }
  mean = (n > 0 ? sum/n : -1);
  keep_quality = (is_invariant || (is_snp && qual >= 30));
  if(keep_allele && keep_quality && miss <= 0.50 && mean >= 5 && mean <= 20) {
    print chrom, pos, pos;
  }
}' "${METRICS}" > "${KEEP_REGIONS}"

bcftools view \
  --threads "${THREADS}" \
  -R "${KEEP_REGIONS}" \
  -Oz \
  -o "${FINAL_VCF}" \
  "${TAG_BCF}"
bcftools index --threads "${THREADS}" -f "${FINAL_VCF}"

{
  echo -e "vcf\t${FINAL_VCF}"
  echo -e "samples\t${N_SAMPLES}"
  echo -e "contig\t${CHR}"
  echo -e "fourfold_input_sites\t${N_FOURFOLD}"
  echo -e "kept_callable_fourfold_sites\t$(wc -l < "${KEEP_REGIONS}")"
  echo -e "records\t$(bcftools index -n "${FINAL_VCF}")"
  echo -e "variant_records\t$(bcftools view -H "${FINAL_VCF}" | awk '$5!="." {n++} END{print n+0}')"
  echo -e "invariant_records\t$(bcftools view -H "${FINAL_VCF}" | awk '$5=="." {n++} END{print n+0}')"
  echo -e "sample_file\t${SELECTED}"
  echo -e "site_file\t${FOURFOLD_SITES}"
  echo -e "filters\tcorrected 662 guttatus samples; removed PAR, IM, ICE, Hoh, Deer Creek; 4-fold coordinates only; GT DP<3 masked missing; biallelic SNPs require QUAL>=30; invariant ALT=. sites do not require QUAL; both require F_MISSING<=0.50 and 5<=meanDP<=20; no MAF filter; no LD pruning"
} > "${SUMMARY}"

echo "Final ${CHR} 4-fold callable no-MAF VCF ready: ${FINAL_VCF}"
