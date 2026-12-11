#!/usr/bin/env bash
#SBATCH --job-name=h12_100kb
#SBATCH --partition=ycga
#SBATCH --time=1-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --array=1-28
#SBATCH --output=scripts/logs/%x_%A_%a.out
#SBATCH --error=scripts/logs/%x_%A_%a.err

set -euo pipefail

module purge
module load Java/11.0.16
module load BCFtools/1.21-GCC-12.2.0

BASE=${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}
OUT=${OUT:-${BASE}/selection_scans/h12_h2h1_100kb}
BEAGLE=${BEAGLE:-${BASE}/argscape_test_chr1/tools/beagle.29Oct24.c8e.jar}
THREADS=${SLURM_CPUS_PER_TASK:-8}
WINDOW_SIZE=${WINDOW_SIZE:-100000}
MIN_SNPS=${MIN_SNPS:-2}
SEED=${SEED:-20260701}
CONTIGS=(Chr_01 Chr_02 Chr_03 Chr_04 Chr_05 Chr_06 Chr_07 Chr_08 Chr_09 Chr_10 Chr_11 Chr_12 Chr_13 Chr_14)
TIERS=(unmasked snpable_masked)
FOCAL_GROUPS=(coast_anc_node997 coast_der_node1057 north_anc_node672 north_der_node968 south_anc_node1145_noSCH south_der_node1194)

task=$((SLURM_ARRAY_TASK_ID - 1))
tier_idx=$((task / 14))
chr_idx=$((task % 14))
TIER=${TIERS[$tier_idx]}
CHR=${CONTIGS[$chr_idx]}

case "${TIER}" in
  unmasked)
    INPUT=${BASE}/smcpp_runs/smcpp_six_focal_variant_mask/vcf/by_chr/six_focal.${CHR}.variant_only.no_maf.vcf.gz
    ;;
  snpable_masked)
    INPUT=${BASE}/selection_scans/ld_decay_six_focal_poplddecay_snpable_filtered/vcf/by_chr/six_focal.${CHR}.variant_only.no_maf.snpable_filtered.vcf.gz
    ;;
  *)
    echo "Unknown tier ${TIER}" >&2
    exit 1
    ;;
esac

[[ -s "${BEAGLE}" ]] || { echo "Missing Beagle jar: ${BEAGLE}" >&2; exit 1; }
[[ -s "${INPUT}" && ( -s "${INPUT}.csi" || -s "${INPUT}.tbi" ) ]] || { echo "Missing indexed input VCF: ${INPUT}" >&2; exit 1; }

mkdir -p "${OUT}/${TIER}"/{phased/by_chr,windows/by_chr,summary} "${BASE}/scripts/logs"

PREFIX=${OUT}/${TIER}/phased/by_chr/six_focal.${CHR}.variant_only.no_maf.${TIER}.beagle_phased
PHASED=${PREFIX}.vcf.gz

if [[ ! -s "${PHASED}" ]]; then
  java -Xmx80g -jar "${BEAGLE}" \
    gt="${INPUT}" \
    out="${PREFIX}" \
    nthreads="${THREADS}" \
    impute=true \
    seed="${SEED}"
  bcftools index --threads "${THREADS}" -f "${PHASED}"
else
  echo "Using existing phased VCF: ${PHASED}"
fi

{
  echo -e "tier\t${TIER}"
  echo -e "chrom\t${CHR}"
  echo -e "input_vcf\t${INPUT}"
  echo -e "phased_vcf\t${PHASED}"
  echo -e "samples\t$(bcftools query -l "${PHASED}" | wc -l)"
  echo -e "variants\t$(bcftools index -n "${PHASED}")"
  echo "phase_status_first_100000_gt"
  set +o pipefail
  bcftools query -f '[%GT\n]' "${PHASED}" | head -n 100000 | awk '
    /\|/ {phased++}
    /\// {unphased++}
    /\./ {missing++}
    END {
      print "phased_GT\t" phased+0;
      print "unphased_GT\t" unphased+0;
      print "missing_or_partial_GT\t" missing+0;
    }'
  set -o pipefail
} > "${OUT}/${TIER}/summary/${CHR}.phase_summary.tsv"

for GROUP in "${FOCAL_GROUPS[@]}"; do
  SAMPLE_LIST=${BASE}/selection_scans/six_focal_groups/samples/${GROUP}.samples.txt
  RESULT=${OUT}/${TIER}/windows/by_chr/${GROUP}.${CHR}.h12_h2h1_100kb.tsv
  python3 "${BASE}/scripts/291_calc_h12_h2h1_100kb_from_phased_vcf.py" \
    --vcf "${PHASED}" \
    --samples "${SAMPLE_LIST}" \
    --group "${GROUP}" \
    --chrom "${CHR}" \
    --window-size "${WINDOW_SIZE}" \
    --min-snps "${MIN_SNPS}" \
    --out "${RESULT}"
done

echo "Completed H12/H2H1 ${TIER} ${CHR}"
