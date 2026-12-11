#!/usr/bin/env bash
#SBATCH --job-name=gea55_4fov1M
#SBATCH --output=scripts/logs/gea55_4fov1M_%j.out
#SBATCH --error=scripts/logs/gea55_4fov1M_%j.err
#SBATCH --cpus-per-task=30
#SBATCH --mem=120G
#SBATCH --time=8:00:00
#SBATCH --partition=ycga,scavenge

set -euo pipefail

module load BCFtools/1.21-GCC-13.3.0
module load PLINK/1.9b_6.21-x86_64

BASE=${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}
WORK=${WORK:-${BASE}/gea_baypass_55pop_genomewide_filtered_snps}
OUTDIR=${OUTDIR:-${WORK}/omega_4fold1M}
PREFIX=${PREFIX:-gea55_filteredGEA_4foldOverlap_1M_omega}
GEA_VCF=${GEA_VCF:-${WORK}/vcf/gea55_genomewide_filtered_snps.filtered_source.sample559.missing50.no_ld.no_4fold.unique_ids.vcf.gz}
FOURFOLD_POSITIONS=${FOURFOLD_POSITIONS:-${BASE}/diversity_4fold_callable_no_maf_662/annotation_derived_4fold/mimulus_v3.degeneracy_col5eq4.fourfold.positions.tsv}
POP_ORDER=${POP_ORDER:-${WORK}/env_pca/gea55_population_order.tsv}
SAMPLE_TO_POP=${SAMPLE_TO_POP:-${WORK}/metadata/gea55_genomewide_filtered_snps.sample_to_population.tsv}
N_SITES=${N_SITES:-1000000}
SEED=${SEED:-20260716}
THREADS=${SLURM_CPUS_PER_TASK:-30}

FOURFOLD_REGIONS=${OUTDIR}/positions/fourfold_degeneracy.positions.regions.tsv
OVERLAP_SITES=${OUTDIR}/positions/gea_filtered_x_fourfold.overlap_sites.tsv
PICK_SITES=${OUTDIR}/positions/gea_filtered_x_fourfold.random${N_SITES}.seed${SEED}.sites.tsv
PICK_REGIONS=${OUTDIR}/positions/gea_filtered_x_fourfold.random${N_SITES}.seed${SEED}.regions.tsv
SUBSET_VCF=${OUTDIR}/vcf/${PREFIX}.vcf.gz
PLINK_RAW=${OUTDIR}/plink/${PREFIX}.raw
PLINK_POP=${OUTDIR}/plink/${PREFIX}.pop
FRQ=${PLINK_POP}_freq.frq.strat

cd "${BASE}"
mkdir -p "${OUTDIR}"/{positions,vcf,plink,baypass_inputs,tmp} scripts/logs

for path in "${GEA_VCF}" "${GEA_VCF}.csi" "${FOURFOLD_POSITIONS}" "${POP_ORDER}" "${SAMPLE_TO_POP}"; do
  [[ -s "${path}" ]] || { echo "missing input: ${path}" >&2; exit 2; }
done

rm -f "${OVERLAP_SITES}" "${PICK_SITES}" "${PICK_REGIONS}"
rm -f "${SUBSET_VCF}" "${SUBSET_VCF}.csi"
rm -f "${PLINK_RAW}".* "${PLINK_POP}".* "${PLINK_POP}_freq".*
rm -f "${OUTDIR}/baypass_inputs/${PREFIX}".*

if [[ ! -s "${FOURFOLD_REGIONS}" ]]; then
  echo "[INFO] Creating 4-fold position region file from ${FOURFOLD_POSITIONS}"
  awk 'BEGIN{OFS="\t"} NR==1 && tolower($1) ~ /^chrom$/ {next} {print $1,$2,$2}' \
    "${FOURFOLD_POSITIONS}" > "${FOURFOLD_REGIONS}"
fi

echo "[INFO] Intersecting already-filtered GEA VCF with 4-fold positions"
bcftools view --threads "${THREADS}" \
  -R "${FOURFOLD_REGIONS}" \
  -Ou "${GEA_VCF}" \
| bcftools query -f '%CHROM\t%POS\n' \
  > "${OVERLAP_SITES}"

n_overlap=$(wc -l < "${OVERLAP_SITES}")
if (( n_overlap < N_SITES )); then
  echo "Only ${n_overlap} filtered GEA SNPs overlap 4-fold positions; requested ${N_SITES}" >&2
  exit 3
fi

echo "[INFO] Randomly sampling ${N_SITES} overlap positions with seed ${SEED}"
awk -v k="${N_SITES}" -v seed="${SEED}" '
BEGIN{srand(seed)}
NR<=k {a[NR]=$0; next}
{
  i=int(rand()*NR)+1
  if (i<=k) a[i]=$0
}
END{
  for(i=1;i<=k;i++) print a[i]
}' "${OVERLAP_SITES}" | sort -k1,1 -k2,2n > "${PICK_SITES}"

awk 'BEGIN{OFS="\t"} {print $1,$2,$2}' "${PICK_SITES}" > "${PICK_REGIONS}"

echo "[INFO] Extracting sampled 4-fold-overlap sites from already-filtered GEA VCF"
bcftools view --threads "${THREADS}" \
  -R "${PICK_REGIONS}" \
  -Oz -o "${SUBSET_VCF}" "${GEA_VCF}"
bcftools index --threads "${THREADS}" -f "${SUBSET_VCF}"

echo "[INFO] Converting sampled overlap VCF to BayPass population allele counts"
plink --vcf "${SUBSET_VCF}" \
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
  --out-dir "${OUTDIR}/baypass_inputs" \
  --prefix "${PREFIX}"

rm -f "${PLINK_RAW}.ped" "${PLINK_RAW}.map" "${PLINK_POP}.ped"

{
  echo -e "gea_filtered_vcf\t${GEA_VCF}"
  echo -e "fourfold_position_source\t${FOURFOLD_POSITIONS}"
  echo -e "population_order\t${POP_ORDER}"
  echo -e "sample_to_population\t${SAMPLE_TO_POP}"
  echo -e "filter\talready-filtered 559-sample GEA VCF intersected with 4-fold SNP positions"
  echo -e "n_overlap_sites\t${n_overlap}"
  echo -e "n_sampled_sites\t${N_SITES}"
  echo -e "random_seed\t${SEED}"
  echo -e "sampled_sites\t${PICK_SITES}"
  echo -e "sampled_vcf\t${SUBSET_VCF}"
  echo -e "baypass_geno\t${OUTDIR}/baypass_inputs/${PREFIX}.baypass.geno"
  echo -e "baypass_map\t${OUTDIR}/baypass_inputs/${PREFIX}.map"
  echo -e "baypass_snp_index\t${OUTDIR}/baypass_inputs/${PREFIX}.snp_index.tsv"
} > "${OUTDIR}/${PREFIX}.prep_summary.tsv"

echo "[DONE] 1M filtered-GEA x 4-fold overlap omega BayPass input ready under ${OUTDIR}"
