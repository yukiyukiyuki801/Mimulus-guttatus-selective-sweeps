#!/usr/bin/env bash
#SBATCH --job-name=ch4_pca_662
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/ch4_pca_662.%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/ch4_pca_662.%j.err
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --partition=day

set -euo pipefail

module load BCFtools
module load PLINK/2_avx2_20221024

THREADS="${SLURM_CPUS_PER_TASK:-16}"
BASE="/home/ps2327/ycga_work/mimulus/ch4"
VCF="${BASE}/inputs_4fold_ldpruned/vcfs/guttatus.filtered.4fold.qc.ldpruned.vcf.gz"
REMOVE_TSV="${BASE}/iqtree_plus_porch/clade_annotation/iqtree_remove5_contamination_removed_tips.tsv"
OUTDIR="${BASE}/pca_shared_snps"
PREFIX="${OUTDIR}/guttatus_4fold_ldpruned_remove5_662"
REMOVE_FILE="${OUTDIR}/remove5_plink_ids.tsv"

mkdir -p "${OUTDIR}"

SAMPLE_COUNT="$(bcftools query -l "${VCF}" | wc -l)"
SITE_COUNT="$(bcftools view --threads "${THREADS}" -H "${VCF}" | wc -l)"

echo "Samples: ${SAMPLE_COUNT}"
echo "Sites:   ${SITE_COUNT}"

if [[ "${SAMPLE_COUNT}" -ne 667 ]]; then
  echo "ERROR: expected 667 guttatus samples, found ${SAMPLE_COUNT}" >&2
  exit 1
fi

[[ -s "${REMOVE_TSV}" ]] || { echo "ERROR: missing removal table: ${REMOVE_TSV}" >&2; exit 1; }
awk 'BEGIN{FS=OFS="\t"} NR>1 {print $1,$1}' "${REMOVE_TSV}" > "${REMOVE_FILE}"
if [[ "$(wc -l < "${REMOVE_FILE}")" -ne 5 ]]; then
  echo "ERROR: expected 5 samples in ${REMOVE_FILE}" >&2
  exit 1
fi

plink2 \
  --threads "${THREADS}" \
  --memory 45000 \
  --vcf "${VCF}" \
  --allow-extra-chr \
  --double-id \
  --remove "${REMOVE_FILE}" \
  --set-missing-var-ids @:# \
  --pca 20 meanimpute \
  --out "${PREFIX}"

PCA_SAMPLE_COUNT="$(awk 'NR>1 {n++} END {print n+0}' "${PREFIX}.eigenvec")"
if [[ "${PCA_SAMPLE_COUNT}" -ne 662 ]]; then
  echo "ERROR: expected 662 PCA samples, found ${PCA_SAMPLE_COUNT}" >&2
  exit 1
fi

echo "PCA eigenvectors: ${PREFIX}.eigenvec"
echo "PCA eigenvalues:  ${PREFIX}.eigenval"
echo "Done."
