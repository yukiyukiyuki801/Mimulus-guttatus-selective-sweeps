#!/usr/bin/env bash
#SBATCH --job-name=gea55_prep_fast
#SBATCH --output=scripts/logs/gea55_prep_fast_%j.out
#SBATCH --error=scripts/logs/gea55_prep_fast_%j.err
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
INPUT=${INPUT:-${BASE}/hutchinson_variable.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf.gz}
POP_ORDER=${POP_ORDER:-${WORK}/env_pca/gea55_population_order.tsv}
SAMPLE_LIST_DIR=${SAMPLE_LIST_DIR:-${BASE}/population_diversity_662_corrected_4fold/merged50km_cladeaware_max20_min4.population_sample_lists}
CHUNK_SIZE=${CHUNK_SIZE:-5000}
OMEGA_NSITES=${OMEGA_NSITES:-10000}
OMEGA_SEED=${OMEGA_SEED:-20260715}
THREADS=${SLURM_CPUS_PER_TASK:-30}

cd "${BASE}"
mkdir -p "${WORK}"/{metadata,vcf,tmp,plink,baypass_inputs,chunks,omega} scripts/logs

python3 scripts/501_gea_baypass55_plink_helpers.py metadata \
  --sample-list-dir "${SAMPLE_LIST_DIR}" \
  --pop-order "${POP_ORDER}" \
  --out-dir "${WORK}/metadata" \
  --prefix "${PREFIX}"

SAMPLES=${WORK}/metadata/${PREFIX}.samples.txt
SAMPLE_TO_POP=${WORK}/metadata/${PREFIX}.sample_to_population.tsv
TAG=${WORK}/tmp/${PREFIX}.filtered_source.sample559.tags.bcf
FILTERED=${WORK}/vcf/${PREFIX}.filtered_source.sample559.missing50.no_ld.no_4fold.vcf.gz
FILTER_SUMMARY=${WORK}/vcf/${PREFIX}.filtered_source.sample559.missing50.no_ld.no_4fold.summary.tsv
PLINK_RAW=${WORK}/plink/${PREFIX}.raw
PLINK_POP=${WORK}/plink/${PREFIX}.pop
FRQ=${PLINK_POP}_freq.frq.strat

rm -f "${TAG}" "${TAG}.csi" "${FILTERED}" "${FILTERED}.csi" "${FILTERED}.tbi"
rm -f "${PLINK_RAW}".* "${PLINK_POP}".* "${PLINK_POP}_freq".*

bcftools view --threads "${THREADS}" -S "${SAMPLES}" -m2 -M2 -v snps -Ou "${INPUT}" |
  bcftools +fill-tags --threads "${THREADS}" -Ob -o "${TAG}" -- -t F_MISSING
bcftools index --threads "${THREADS}" -f "${TAG}"

bcftools view --threads "${THREADS}" \
  -i 'INFO/F_MISSING<=0.5' \
  -Oz -o "${FILTERED}" "${TAG}"
bcftools index --threads "${THREADS}" -f "${FILTERED}"

{
  echo -e "source_vcf\t${INPUT}"
  echo -e "filtered_vcf\t${FILTERED}"
  echo -e "samples\t$(bcftools query -l "${FILTERED}" | wc -l)"
  echo -e "variant_records\t$(bcftools index -n "${FILTERED}")"
  echo -e "filters\tStarting from existing filtered variable VCF hutchinson_variable.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf.gz; 559 GEA samples; biallelic SNPs; F_MISSING<=0.50 recalculated after sample subset; no LD pruning; no four-fold restriction; no SNPable/repetitive mask"
} > "${FILTER_SUMMARY}"

plink --vcf "${FILTERED}" \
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

rm -f "${TAG}" "${TAG}.csi" "${PLINK_RAW}.ped" "${PLINK_RAW}.map" "${PLINK_POP}.ped"

echo "Fast PLINK BayPass prep complete under ${WORK}"
echo "Filtered VCF summary: ${FILTER_SUMMARY}"
echo "BayPass summary: ${WORK}/baypass_inputs/${PREFIX}.conversion_summary.tsv"
