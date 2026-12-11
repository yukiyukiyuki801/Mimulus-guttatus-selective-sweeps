#!/usr/bin/env bash
#SBATCH --job-name=salinity_pca
#SBATCH --output=salinity_pca_checks.%j.out
#SBATCH --error=salinity_pca_checks.%j.err
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --partition=day
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORKDIR="${SCRIPT_DIR}/pca_salinity"
mkdir -p "${WORKDIR}"
cd "${WORKDIR}"

VCF="${SCRIPT_DIR}/../merged_overlap_plus_northern_decorus_8samples.vcf.gz"
ANNOTATION="${SCRIPT_DIR}/939_with_population_names_with_adaptive_5_zone.csv"
PREFIX="salinity_overlap_max20missing"
PLINK_PREFIX="${PREFIX}.plink"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

module load BCFtools/1.16-GCCcore-10.2.0
module load PLINK/2_avx2_20221024
module load Python/3.12.3-GCCcore-13.3.0
module load Python-bundle-PyPI/2024.06-GCCcore-13.3.0
module load R/4.2.0-foss-2020b
export MPLCONFIGDIR=/tmp

if [[ ! -f "${VCF}" ]]; then
  echo "Missing input VCF: ${VCF}" >&2
  exit 1
fi

rm -f \
  "${PREFIX}.metadata.txt" \
  "${PREFIX}.scores.tsv" \
  "${PREFIX}.plot_metadata.tsv" \
  "${PREFIX}.step1_popcode_polygons.pdf" \
  "${PREFIX}.step1_popcode_polygons.pc2_lt_neg0.1.pdf" \
  "${PREFIX}.step1_popcode_polygons.pc2_gt_0.1.pdf" \
  "${PREFIX}.step1_popcode_polygons.pc2_gt_neg0.1.pdf" \
  "${PREFIX}.step2_tbd_centroid_representatives.pdf" \
  "${PREFIX}.step2_tbd_centroid_representatives.tsv" \
  "${PREFIX}.step2_all_tbd_scores.tsv" \
  "${PREFIX}.step2_tbd_only_colored_by_spp_new.pdf" \
  "${PREFIX}.step2_tbd_centroid_representatives.pc2_lt_neg0.1.pdf" \
  "${PREFIX}.step2_tbd_centroid_representatives.pc2_gt_0.1.pdf" \
  "${PREFIX}.step2_tbd_centroid_representatives.pc2_gt_neg0.1.pdf" \
  "${PREFIX}.step2_tbd_only_colored_by_spp_new.pc2_lt_neg0.1.pdf" \
  "${PREFIX}.step2_tbd_only_colored_by_spp_new.pc2_gt_0.1.pdf" \
  "${PREFIX}.step2_tbd_only_colored_by_spp_new.pc2_gt_neg0.1.pdf" \
  "${PREFIX}.step3_popcode_variation.pdf" \
  "${PREFIX}.step3_popcode_variation.tsv" \
  "${PREFIX}.step3_threshold.txt" \
  "${PLINK_PREFIX}.eigenval" \
  "${PLINK_PREFIX}.eigenvec" \
  "${PLINK_PREFIX}.log"

if [[ ! -f "${VCF}.csi" && ! -f "${VCF}.tbi" ]]; then
  bcftools index --threads "${THREADS}" -f "${VCF}"
fi

TOTAL_SITES=$(bcftools index -n "${VCF}")

plink2 \
  --threads "${THREADS}" \
  --memory 30000 \
  --vcf "${VCF}" \
  --allow-extra-chr \
  --double-id \
  --pca 10 meanimpute \
  --out "${PLINK_PREFIX}"

python "${SCRIPT_DIR}/salinity_pca_checks.py" \
  --script-dir "${SCRIPT_DIR}" \
  --eigenvec "${PLINK_PREFIX}.eigenvec" \
  --eigenval "${PLINK_PREFIX}.eigenval" \
  --annotation-file "${ANNOTATION}" \
  --out-prefix "${PREFIX}" \
  --total-sites "${TOTAL_SITES}"

Rscript "${SCRIPT_DIR}/salinity_pca_plots.R" \
  "${PREFIX}.scores.tsv" \
  "${PREFIX}.step2_tbd_centroid_representatives.tsv" \
  "${PREFIX}.step2_all_tbd_scores.tsv" \
  "${PREFIX}.step3_popcode_variation.tsv" \
  "${PREFIX}"

echo "Step 1 PDF: ${PREFIX}.step1_popcode_polygons.pdf"
echo "Step 1 high-PC2 PDF: ${PREFIX}.step1_popcode_polygons.pc2_gt_neg0.1.pdf"
echo "Step 2 PDF: ${PREFIX}.step2_tbd_centroid_representatives.pdf"
echo "Step 2 high-PC2 PDF: ${PREFIX}.step2_tbd_centroid_representatives.pc2_gt_neg0.1.pdf"
echo "Step 2 TBD-only PDF: ${PREFIX}.step2_tbd_only_colored_by_spp_new.pdf"
echo "Step 2 TBD-only high-PC2 PDF: ${PREFIX}.step2_tbd_only_colored_by_spp_new.pc2_gt_neg0.1.pdf"
echo "Step 3 PDF: ${PREFIX}.step3_popcode_variation.pdf"
