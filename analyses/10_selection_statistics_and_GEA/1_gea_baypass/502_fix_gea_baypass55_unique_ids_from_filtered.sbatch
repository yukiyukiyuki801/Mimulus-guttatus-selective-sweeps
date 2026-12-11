#!/usr/bin/env bash
#SBATCH --job-name=gea55_fix_ids
#SBATCH --output=scripts/logs/gea55_fix_ids_%j.out
#SBATCH --error=scripts/logs/gea55_fix_ids_%j.err
#SBATCH --cpus-per-task=30
#SBATCH --mem=120G
#SBATCH --time=12:00:00
#SBATCH --partition=ycga,scavenge

set -euo pipefail

module load BCFtools/1.21-GCC-13.3.0
module load PLINK/1.9b_6.21-x86_64

BASE=${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}
WORK=${WORK:-${BASE}/gea_baypass_55pop_genomewide_filtered_snps}
PREFIX=${PREFIX:-gea55_genomewide_filtered_snps}
POP_ORDER=${POP_ORDER:-${WORK}/env_pca/gea55_population_order.tsv}
CHUNK_SIZE=${CHUNK_SIZE:-5000}
OMEGA_NSITES=${OMEGA_NSITES:-10000}
OMEGA_SEED=${OMEGA_SEED:-20260715}
THREADS=${SLURM_CPUS_PER_TASK:-30}

FILTERED=${WORK}/vcf/${PREFIX}.filtered_source.sample559.missing50.no_ld.no_4fold.vcf.gz
IDFIXED=${WORK}/vcf/${PREFIX}.filtered_source.sample559.missing50.no_ld.no_4fold.unique_ids.vcf.gz
SAMPLE_TO_POP=${WORK}/metadata/${PREFIX}.sample_to_population.tsv
PLINK_RAW=${WORK}/plink/${PREFIX}.raw_unique_ids
PLINK_POP=${WORK}/plink/${PREFIX}.pop_unique_ids
FRQ=${PLINK_POP}_freq.frq.strat

cd "${BASE}"
mkdir -p "${WORK}"/{vcf,plink,baypass_inputs,chunks,omega,tmp} scripts/logs

if [[ ! -s "${FILTERED}" ]]; then
  echo "Missing filtered VCF: ${FILTERED}" >&2
  exit 1
fi
if [[ ! -s "${SAMPLE_TO_POP}" ]]; then
  echo "Missing sample-to-population map: ${SAMPLE_TO_POP}" >&2
  exit 1
fi

mkdir -p "${WORK}/bad_duplicate_id_outputs"
for d in baypass_inputs chunks omega; do
  if compgen -G "${WORK}/${d}/${PREFIX}*" > /dev/null; then
    mv "${WORK}/${d}/${PREFIX}"* "${WORK}/bad_duplicate_id_outputs"/
  fi
done
rm -f "${IDFIXED}" "${IDFIXED}.csi" "${IDFIXED}.tbi"
rm -f "${PLINK_RAW}".* "${PLINK_POP}".* "${PLINK_POP}_freq".*

bcftools annotate --threads "${THREADS}" \
  --set-id '%CHROM:%POS:%REF:%ALT' \
  -Oz -o "${IDFIXED}" "${FILTERED}"
bcftools index --threads "${THREADS}" -f "${IDFIXED}"

plink --vcf "${IDFIXED}" \
  --recode \
  --double-id \
  --allow-extra-chr \
  --threads "${THREADS}" \
  --out "${PLINK_RAW}"

python3 scripts/501_gea_baypass55_plink_helpers.py rewrite-ped \
  --in-ped "${PLINK_RAW}.ped" \
  --sample-to-population "${SAMPLE_TO_POP}" \
  --out-ped "${PLINK_POP}.ped"
cp "${PLINK_RAW}.map" "${PLINK_POP}.map"

plink --file "${PLINK_POP}" \
  --double-id \
  --allow-extra-chr \
  --freq counts \
  --family \
  --out "${PLINK_POP}_freq" \
  --threads "${THREADS}"

python3 scripts/501_gea_baypass55_plink_helpers.py frq-to-baypass \
  --frq "${FRQ}" \
  --map "${PLINK_POP}.map" \
  --pop-order "${POP_ORDER}" \
  --out-dir "${WORK}/baypass_inputs" \
  --prefix "${PREFIX}"

python3 scripts/491_split_gea_baypass55_chunks.py \
  --input-dir "${WORK}/baypass_inputs" \
  --out-dir "${WORK}/chunks" \
  --prefix "${PREFIX}" \
  --chunk-size "${CHUNK_SIZE}"

python3 scripts/492_sample_gea_baypass55_omega_subset.py \
  --geno "${WORK}/baypass_inputs/${PREFIX}.baypass.geno" \
  --out "${WORK}/omega/${PREFIX}.omega_subset.geno" \
  --n-sites "${OMEGA_NSITES}" \
  --seed "${OMEGA_SEED}"

rm -f "${PLINK_RAW}.ped" "${PLINK_RAW}.map" "${PLINK_POP}.ped"

{
  echo -e "filtered_vcf\t${FILTERED}"
  echo -e "unique_id_vcf\t${IDFIXED}"
  echo -e "id_rule\t%CHROM:%POS:%REF:%ALT"
  echo -e "plink_frq\t${FRQ}"
  echo -e "baypass_summary\t${WORK}/baypass_inputs/${PREFIX}.conversion_summary.tsv"
} > "${WORK}/vcf/${PREFIX}.unique_id_repair.summary.tsv"

echo "GEA BayPass unique-ID repair complete under ${WORK}"
