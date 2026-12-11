#!/usr/bin/env bash
#SBATCH --job-name=roh6_m20
#SBATCH --output=scripts/logs/%x_%j.out
#SBATCH --error=scripts/logs/%x_%j.err
#SBATCH --partition=ycga
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G

set -euo pipefail

module purge
module load BCFtools/1.21-GCC-12.2.0
module load PLINK/1.9b_6.21-x86_64
module load R-bundle-CRAN/2024.06-foss-2022b

BASE=${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}
IN_DIR=${IN_DIR:-${BASE}/selection_scans/ld_decay_six_focal_poplddecay_snpable_filtered/vcf/by_chr}
OUT=${OUT:-${BASE}/roh_six_focal_snpable_maf05_missing20}
THREADS=${SLURM_CPUS_PER_TASK:-8}
MISS_MAX=${MISS_MAX:-0.2}
MAF_MIN=${MAF_MIN:-0.05}

mkdir -p "${OUT}"/{vcf,plink,roh,tables,plots,logs} "${BASE}/scripts/logs"
cd "${BASE}"

VCF_LIST=${OUT}/vcf/six_focal.snpable_filtered.by_chr_vcfs.txt
FILTERED=${OUT}/vcf/six_focal.snpable.maf05.missing_lt20.vcf.gz
PLINK_PREFIX=${OUT}/plink/six_focal.snpable.maf05.missing_lt20
ROH_PREFIX_BASE=${OUT}/roh/six_focal.snpable.maf05.missing_lt20
SUMMARY=${OUT}/tables/six_focal_roh_filter_summary.tsv

rm -f "${VCF_LIST}"
rm -f "${PLINK_PREFIX}".*
rm -f "${ROH_PREFIX_BASE}".min*.*

for chr in Chr_{01..14}; do
  vcf=${IN_DIR}/six_focal.${chr}.variant_only.no_maf.snpable_filtered.vcf.gz
  [[ -s "${vcf}" ]] || { echo "Missing ${vcf}" >&2; exit 1; }
  echo "${vcf}" >> "${VCF_LIST}"
done

if [[ ! -s "${FILTERED}" || ! -s "${FILTERED}.csi" ]]; then
  rm -f "${FILTERED}" "${FILTERED}.csi" "${FILTERED}.tbi"
  bcftools concat --threads "${THREADS}" -f "${VCF_LIST}" -Ou |
    bcftools +fill-tags --threads "${THREADS}" -Ou -- -t F_MISSING,MAF |
    bcftools view --threads "${THREADS}" \
      -i "INFO/F_MISSING<${MISS_MAX} && INFO/MAF>=${MAF_MIN}" \
      -Oz -o "${FILTERED}"
  bcftools index --threads "${THREADS}" -f "${FILTERED}"
fi

plink \
  --vcf "${FILTERED}" \
  --make-bed \
  --double-id \
  --allow-extra-chr \
  --set-missing-var-ids @:# \
  --out "${PLINK_PREFIX}" \
  --threads "${THREADS}"

for min_kb in 100 300 500; do
  plink \
    --bfile "${PLINK_PREFIX}" \
    --allow-extra-chr \
    --homozyg \
    --homozyg-kb "${min_kb}" \
    --homozyg-snp 50 \
    --homozyg-density 50 \
    --homozyg-gap 1000 \
    --homozyg-window-snp 50 \
    --homozyg-window-het 1 \
    --homozyg-window-missing 5 \
    --homozyg-window-threshold 0.05 \
    --out "${ROH_PREFIX_BASE}.min${min_kb}kb" \
    --threads "${THREADS}"
done

callable_bp=$(awk 'BEGIN{FS=OFS="\t"} $1=="assumed_callable_bp_chrom_length_minus_total_mask"{s+=$2} END{print s+0}' smcpp_runs/smcpp_six_focal_variant_mask/summary/six_focal.Chr_*.variant_mask.summary.tsv)
samples=$(bcftools query -l "${FILTERED}" | wc -l)
sites=$(bcftools index -n "${FILTERED}")

{
  echo -e "input_vcf_dir\t${IN_DIR}"
  echo -e "output_vcf\t${FILTERED}"
  echo -e "plink_prefix\t${PLINK_PREFIX}"
  echo -e "roh_prefix_base\t${ROH_PREFIX_BASE}"
  echo -e "samples\t${samples}"
  echo -e "sites_after_maf_missing_filter\t${sites}"
  echo -e "maf_filter\tINFO/MAF>=${MAF_MIN}"
  echo -e "missingness_filter\tINFO/F_MISSING<${MISS_MAX}"
  echo -e "callable_bp_denominator\t${callable_bp}"
  echo -e "roh_min_kb_values\t100,300,500"
  echo -e "roh_parameters\tplink --homozyg --homozyg-kb {100,300,500} --homozyg-snp 50 --homozyg-density 50 --homozyg-gap 1000 --homozyg-window-snp 50 --homozyg-window-het 1 --homozyg-window-missing 5 --homozyg-window-threshold 0.05"
} > "${SUMMARY}"

Rscript scripts/543_summarize_plot_roh_six_focal.R "${BASE}" "${OUT}"

echo "ROH workflow complete: ${OUT}"
