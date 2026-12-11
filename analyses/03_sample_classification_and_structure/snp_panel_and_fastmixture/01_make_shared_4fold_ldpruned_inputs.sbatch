#!/bin/bash
#SBATCH --job-name=ch4_4fold_inputs
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/ch4_4fold_inputs_%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/ch4_4fold_inputs_%j.err
#SBATCH --time=1-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --partition=day

set -euo pipefail

module load BCFtools
module load VCFtools
module load PLINK/2_avx2_20221024 || module load PLINK/1.9b_6.21-x86_64 || true

THREADS="${SLURM_CPUS_PER_TASK:-32}"

CH4="/home/ps2327/ycga_work/mimulus/ch4"
METADATA="/vast/palmer/scratch/coughlan/ps2327/redo_new_vcf_939/939_with_population_names_with_adaptive_5_zone.reclassified.csv"

# Filtered all-sites Hutchinson VCF. This is the main source for guttatus samples.
HUTCH_ALLSITES="${CH4}/hutchinson_allsites.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf.gz"

# Four-fold site VCF. Only CHROM/POS are used from this file.
FOURFOLD_VCF="${CH4}/hutchinson_filtered_4_fold_only.vcf"

# Source VCF containing the outgroup sample Porch.
PLUS_PORCH_VCF="${CH4}/allIndv_PlusPorch_rename.allSites.vcf.gz"
PORCH_SAMPLE="Porch"

OUTDIR="${CH4}/inputs_4fold_ldpruned"
METADIR="${OUTDIR}/metadata"
SITEDIR="${OUTDIR}/sites"
VCFDIR="${OUTDIR}/vcfs"
PLINKDIR="${OUTDIR}/plink"
LOGDIR="${CH4}/scripts/logs"

mkdir -p "$METADIR" "$SITEDIR" "$VCFDIR" "$PLINKDIR" "$LOGDIR"

GUTTATUS_SAMPLES="${METADIR}/guttatus.samples.txt"
HUTCH_SAMPLES="${METADIR}/hutchinson.vcf.samples.txt"
GUTTATUS_METADATA_SAMPLES="${METADIR}/guttatus.metadata.BAM.samples.txt"
GUTTATUS_MISSING_FROM_VCF="${METADIR}/guttatus.metadata_missing_from_hutchinson_vcf.samples.txt"
FOURFOLD_SITES="${SITEDIR}/fourfold_sites.tsv"
QC_4FOLD_VCF="${VCFDIR}/guttatus.filtered.4fold.qc.vcf.gz"
LD_PREFIX="${PLINKDIR}/guttatus.filtered.4fold.qc"
LD_SITES="${SITEDIR}/guttatus.filtered.4fold.qc.ldpruned.sites.tsv"
SHARED_VCF="${VCFDIR}/guttatus.filtered.4fold.qc.ldpruned.vcf.gz"
PORCH_VCF="${VCFDIR}/porch.filtered.4fold.qc.ldpruned.vcf.gz"
IQTREE_VCF="${VCFDIR}/guttatus.filtered.4fold.qc.ldpruned.plusPorch.vcf.gz"

echo "==> Checking required commands"
command -v bcftools
command -v vcftools
command -v plink2 || command -v plink

echo "==> Checking required input files"
for f in "$METADATA" "$HUTCH_ALLSITES" "$FOURFOLD_VCF" "$PLUS_PORCH_VCF"; do
  [[ -s "$f" ]] || { echo "Missing input: $f" >&2; exit 1; }
done

echo "==> Extracting final-classified guttatus samples"
bcftools query -l "$HUTCH_ALLSITES" | sort -u > "$HUTCH_SAMPLES"

python - "$METADATA" "$GUTTATUS_METADATA_SAMPLES" <<'PY'
import csv
import sys

metadata, out_path = sys.argv[1], sys.argv[2]
with open(metadata, newline="") as handle:
    reader = csv.DictReader(handle)
    required = {"BAM", "final_classification"}
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise SystemExit(f"Missing required metadata columns: {sorted(missing)}")
    samples = sorted({
        row["BAM"].strip()
        for row in reader
        if row["final_classification"].strip().lower() == "guttatus"
        and row["BAM"].strip()
    })

with open(out_path, "w") as out:
    for sample in samples:
        out.write(sample + "\n")

print(f"Wrote {len(samples)} guttatus samples to {out_path}")
PY

comm -12 "$GUTTATUS_METADATA_SAMPLES" "$HUTCH_SAMPLES" > "$GUTTATUS_SAMPLES"
comm -23 "$GUTTATUS_METADATA_SAMPLES" "$HUTCH_SAMPLES" > "$GUTTATUS_MISSING_FROM_VCF"
echo "Guttatus samples in metadata: $(wc -l < "$GUTTATUS_METADATA_SAMPLES")"
echo "Guttatus samples found in Hutchinson VCF: $(wc -l < "$GUTTATUS_SAMPLES")"
echo "Guttatus metadata samples missing from Hutchinson VCF: $(wc -l < "$GUTTATUS_MISSING_FROM_VCF")"

echo "==> Extracting four-fold site list"
if [[ "$FOURFOLD_VCF" == *.gz ]]; then
  bcftools query -f '%CHROM\t%POS\n' "$FOURFOLD_VCF" \
    | sort -k1,1 -k2,2n > "$FOURFOLD_SITES"
else
  awk 'BEGIN{OFS="\t"} /^#/ {next} {print $1,$2}' "$FOURFOLD_VCF" \
    | sort -k1,1 -k2,2n > "$FOURFOLD_SITES"
fi
echo "Four-fold sites: $(wc -l < "$FOURFOLD_SITES")"

echo "==> Subsetting guttatus samples, intersecting four-fold sites, and applying quality filters"
rm -f "$QC_4FOLD_VCF" "${QC_4FOLD_VCF}.tbi" "${QC_4FOLD_VCF}.csi"
vcftools \
  --gzvcf "$HUTCH_ALLSITES" \
  --keep "$GUTTATUS_SAMPLES" \
  --positions "$FOURFOLD_SITES" \
  --remove-indels \
  --min-alleles 2 \
  --max-alleles 2 \
  --maf 0.01 \
  --minQ 30 \
  --minDP 3 \
  --min-meanDP 5 \
  --max-meanDP 20 \
  --recode \
  --recode-INFO-all \
  --stdout \
  | bgzip -@ "$THREADS" -c > "$QC_4FOLD_VCF"
bcftools index --threads "$THREADS" -t "$QC_4FOLD_VCF"

echo -n "QC four-fold samples: "
bcftools query -l "$QC_4FOLD_VCF" | wc -l
echo -n "QC four-fold sites:   "
bcftools view --threads "$THREADS" -H "$QC_4FOLD_VCF" | wc -l

echo "==> LD pruning the same QC four-fold SNP set"
PLINK_CMD="$(command -v plink2 || command -v plink)"
"$PLINK_CMD" \
  --vcf "$QC_4FOLD_VCF" \
  --double-id \
  --allow-extra-chr \
  --set-missing-var-ids @:# \
  --indep-pairwise 50 5 0.2 \
  --threads "$THREADS" \
  --out "$LD_PREFIX"

awk -F ':' 'BEGIN{OFS="\t"} {print $1,$2}' "${LD_PREFIX}.prune.in" \
  | sort -k1,1 -k2,2n > "$LD_SITES"
echo "LD-pruned sites: $(wc -l < "$LD_SITES")"

echo "==> Creating shared PCA/fastmixture/demography VCF"
rm -f "$SHARED_VCF" "${SHARED_VCF}.tbi" "${SHARED_VCF}.csi"
bcftools view \
  --threads "$THREADS" \
  -R "$LD_SITES" \
  -Oz -o "$SHARED_VCF" \
  "$QC_4FOLD_VCF"
bcftools index --threads "$THREADS" -t "$SHARED_VCF"

echo -n "Shared VCF samples: "
bcftools query -l "$SHARED_VCF" | wc -l
echo -n "Shared VCF sites:   "
bcftools view --threads "$THREADS" -H "$SHARED_VCF" | wc -l

echo "==> Extracting Porch at exactly the same LD-pruned sites for IQ-TREE"
rm -f "$PORCH_VCF" "${PORCH_VCF}.tbi" "${PORCH_VCF}.csi"
bcftools view \
  --threads "$THREADS" \
  -s "$PORCH_SAMPLE" \
  -R "$LD_SITES" \
  -m2 -M2 -v snps \
  -Oz -o "$PORCH_VCF" \
  "$PLUS_PORCH_VCF"
bcftools index --threads "$THREADS" -t "$PORCH_VCF"

echo -n "Porch VCF samples: "
bcftools query -l "$PORCH_VCF" | wc -l
echo -n "Porch VCF sites:   "
bcftools view --threads "$THREADS" -H "$PORCH_VCF" | wc -l

echo "==> Merging Porch into the shared VCF for IQ-TREE"
rm -f "$IQTREE_VCF" "${IQTREE_VCF}.tbi" "${IQTREE_VCF}.csi"
bcftools merge \
  --threads "$THREADS" \
  -Oz -o "$IQTREE_VCF" \
  "$SHARED_VCF" \
  "$PORCH_VCF"
bcftools index --threads "$THREADS" -t "$IQTREE_VCF"

echo -n "IQ-TREE VCF samples: "
bcftools query -l "$IQTREE_VCF" | wc -l
echo -n "IQ-TREE VCF sites:   "
bcftools view --threads "$THREADS" -H "$IQTREE_VCF" | wc -l

echo "==> Final outputs"
printf "Guttatus sample list:\t%s\n" "$GUTTATUS_SAMPLES"
printf "Four-fold site list:\t%s\n" "$FOURFOLD_SITES"
printf "LD-pruned site list:\t%s\n" "$LD_SITES"
printf "Shared PCA/fastmixture/demography VCF:\t%s\n" "$SHARED_VCF"
printf "IQ-TREE plus Porch VCF:\t%s\n" "$IQTREE_VCF"

echo "Done."
