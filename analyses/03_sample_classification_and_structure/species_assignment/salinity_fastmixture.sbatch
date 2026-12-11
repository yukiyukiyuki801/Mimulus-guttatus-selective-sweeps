#!/usr/bin/env bash
#SBATCH --job-name=salinity_mix_prep
#SBATCH --output=salinity_fastmixture_prep.%j.out
#SBATCH --error=salinity_fastmixture_prep.%j.err
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --partition=day
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

VCF="${SCRIPT_DIR}/../merged_overlap_plus_northern_decorus_8samples.vcf.gz"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
WORKDIR="${SCRIPT_DIR}/fastmixture_salinity"
FULL_PREFIX="${WORKDIR}/full_dataset"
GROUPS_FILE="${WORKDIR}/groups.txt"

module load PLINK/2_avx2_20221024
module load Python/3.12.3-GCCcore-13.3.0
module load Python-bundle-PyPI/2024.06-GCCcore-13.3.0
export MPLCONFIGDIR=/tmp

if [[ ! -f "${VCF}" ]]; then
  echo "Missing input VCF: ${VCF}" >&2
  exit 1
fi

ANNOTATION="${SCRIPT_DIR}/939_with_population_names_with_adaptive_5_zone.csv"

mkdir -p "${WORKDIR}"

plink2 \
  --threads "${THREADS}" \
  --memory 30000 \
  --vcf "${VCF}" \
  --allow-extra-chr \
  --double-id \
  --snps-only just-acgt \
  --max-alleles 2 \
  --maf 0.01 \
  --make-bed \
  --out "${FULL_PREFIX}"

python - <<PY
import csv
from pathlib import Path

rows = list(csv.DictReader(open("${ANNOTATION}", newline="", encoding="utf-8")))
workdir = Path("${WORKDIR}")
fam_ids = {}
with open(workdir / "full_dataset.fam", "r", encoding="utf-8") as handle:
    for line in handle:
        fields = line.strip().split()
        if len(fields) >= 2:
            fam_ids[fields[1]] = fields[1]

def resolve_sample_id(row):
    bam = row["BAM"].strip()
    if bam in fam_ids:
        return bam
    seq_name = row["SequenceNa"].strip()
    alias = f"{seq_name}_abra2.bam" if seq_name else ""
    if alias in fam_ids:
        return alias
    raise ValueError(f"Sample not found in PLINK fam: {bam}")

ref_samples = [resolve_sample_id(row) for row in rows if row["Spp"] != "TBD"]
groups = sorted({row["spp_new"].strip() for row in rows if row["Spp"] == "TBD"})

with open(workdir / "groups.txt", "w", encoding="utf-8") as handle:
    for group in groups:
        handle.write(group + "\n")

for group in groups:
    keep_path = workdir / f"{group}.keep"
    selected = ref_samples + [
        resolve_sample_id(row)
        for row in rows
        if row["Spp"] == "TBD" and row["spp_new"].strip() == group
    ]
    with open(keep_path, "w", encoding="utf-8") as handle:
        for sample in selected:
            handle.write(f"{sample}\t{sample}\n")
PY

while IFS= read -r GROUP; do
  rm -rf "${WORKDIR:?}/${GROUP}"
done < "${GROUPS_FILE}"

rm -f "${WORKDIR}"/example_fastmixture_left_nontbd_labels*.pdf

GROUP_COUNT=$(wc -l < "${GROUPS_FILE}")
ARRAY_MAX=$((GROUP_COUNT - 1))
ARRAY_JOB_ID=$(sbatch --parsable --dependency=afterok:${SLURM_JOB_ID} --array=0-"${ARRAY_MAX}" "${SCRIPT_DIR}/salinity_fastmixture_array.sbatch")

echo "Prepared fastmixture inputs in ${WORKDIR}/"
echo "Submitted array job ${ARRAY_JOB_ID} with ${GROUP_COUNT} tasks"
