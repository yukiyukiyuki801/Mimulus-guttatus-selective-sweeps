#!/usr/bin/env bash
#SBATCH --job-name=ch4_mix_prep
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/ch4_mix_prep.%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/ch4_mix_prep.%j.err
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
OUTDIR="${BASE}/fastmixture_shared_snps"
PREFIX="${OUTDIR}/guttatus_4fold_ldpruned_667"
SCRIPT_DIR="${BASE}/scripts"

mkdir -p "${OUTDIR}"

SAMPLE_COUNT="$(bcftools query -l "${VCF}" | wc -l)"
SITE_COUNT="$(bcftools view --threads "${THREADS}" -H "${VCF}" | wc -l)"

echo "Samples: ${SAMPLE_COUNT}"
echo "Sites:   ${SITE_COUNT}"

if [[ "${SAMPLE_COUNT}" -ne 667 ]]; then
  echo "ERROR: expected 667 guttatus samples, found ${SAMPLE_COUNT}" >&2
  exit 1
fi

plink2 \
  --threads "${THREADS}" \
  --memory 45000 \
  --vcf "${VCF}" \
  --allow-extra-chr \
  --double-id \
  --snps-only just-acgt \
  --max-alleles 2 \
  --set-missing-var-ids @:# \
  --make-bed \
  --out "${PREFIX}"

FAM_COUNT="$(wc -l < "${PREFIX}.fam")"
if [[ "${FAM_COUNT}" -ne 667 ]]; then
  echo "ERROR: expected 667 samples in PLINK fam, found ${FAM_COUNT}" >&2
  exit 1
fi

ARRAY_JOB_ID="$(sbatch --parsable --dependency=afterok:${SLURM_JOB_ID} --array=2-15 "${SCRIPT_DIR}/05_run_fastmixture_k1_15_array.sbatch")"
SUMMARY_JOB_ID="$(sbatch --parsable --dependency=afterok:${ARRAY_JOB_ID} "${SCRIPT_DIR}/06_summarize_fastmixture_best_k.sbatch")"

echo "Prepared PLINK BED prefix: ${PREFIX}"
echo "Submitted fastmixture K=2..15 array job: ${ARRAY_JOB_ID}"
echo "Submitted best-K summary job:   ${SUMMARY_JOB_ID}"
