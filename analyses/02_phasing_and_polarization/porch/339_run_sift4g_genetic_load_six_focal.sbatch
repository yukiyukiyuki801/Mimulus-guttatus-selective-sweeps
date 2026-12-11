#!/usr/bin/env bash
#SBATCH --job-name=sift4g_load6
#SBATCH --partition=ycga
#SBATCH --time=1-00:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --array=1-14%2
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/genetic_load_six_focal/logs/sift4g_load6_%j.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/genetic_load_six_focal/logs/sift4g_load6_%j.err

set -euo pipefail

ROOT=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
OUT="$ROOT/genetic_load_six_focal/sift4g_six_focal_uniref100"
mkdir -p "$OUT" "$OUT/tmp" "$OUT/outgroup" "$ROOT/genetic_load_six_focal/logs"

module purge
module load BCFtools/1.11-GCC-10.2.0

CHROM=$(printf "Chr_%02d" "${SLURM_ARRAY_TASK_ID:-1}")
FOCAL_VCF="$ROOT/smcpp_runs/smcpp_six_focal_variant_mask/vcf/by_chr/six_focal.${CHROM}.variant_only.no_maf.vcf.gz"
OUTGROUP_ALL="$ROOT/allIndv_PlusPorch_rename.allSites.vcf.gz"
OUTGROUP_VCF="$OUT/outgroup/Porch.${CHROM}.allSites.vcf.gz"
GFF=/gpfs/gibbs/project/coughlan/shared/genomes/ref/annotations/Mguttatusvar_IM62_797_v3.1.gene.gff3.gz
CDS=/gpfs/gibbs/project/coughlan/shared/genomes/ref/annotations/Mguttatusvar_IM62_797_v3.1.cds_primaryTranscriptOnly.fa.gz
PROT=/gpfs/gibbs/project/coughlan/shared/genomes/ref/annotations/Mguttatusvar_IM62_797_v3.1.protein_primaryTranscriptOnly.fa.gz
UNIREf="$ROOT/genetic_load_six_focal/db/uniref100/uniref100.SIFT.fasta"
SIFT4G="$ROOT/tools/sift4g/bin/sift4g"
CHR_OUT="$OUT/by_chr/${CHROM}"
SIFT_INPUT="$CHR_OUT/sift_inputs"
SIFT_OUTPUT="$CHR_OUT/sift4g_predictions"

echo "date=$(date)"
echo "host=$(hostname)"
echo "chrom=$CHROM"
echo "uniref=$UNIREf"
echo "query_proteins=$PROT"
echo "focal_vcf=$FOCAL_VCF"
echo "outgroup_vcf=$OUTGROUP_VCF"

if [[ ! -s "$UNIREf" ]]; then
  echo "ERROR: UniRef100 FASTA not found or empty: $UNIREf" >&2
  exit 2
fi
if [[ ! -x "$SIFT4G" ]]; then
  echo "ERROR: SIFT4G executable not found or not executable: $SIFT4G" >&2
  exit 2
fi
if [[ ! -s "$FOCAL_VCF" ]]; then
  echo "ERROR: focal VCF not found or empty: $FOCAL_VCF" >&2
  exit 2
fi

if [[ ! -s "$OUTGROUP_VCF" ]]; then
  bcftools view \
    -r "$CHROM" \
    -s Porch \
    -Oz \
    -o "$OUTGROUP_VCF" \
    "$OUTGROUP_ALL"
  bcftools index -f "$OUTGROUP_VCF"
fi

mkdir -p "$CHR_OUT"
python "$ROOT/scripts/336_make_sift_substitutions_from_vcf.py" \
  --vcf "$FOCAL_VCF" \
  --gff "$GFF" \
  --cds-fasta "$CDS" \
  --protein-fasta "$PROT" \
  --outdir "$SIFT_INPUT" \
  --outgroup-vcf "$OUTGROUP_VCF" \
  --outgroup-sample Porch \
  --max-substitutions 0

query_count=$(grep -c '^>' "$SIFT_INPUT/sift4g_query.primary_transcripts.fasta" || true)
echo "query_transcripts=$query_count"
if [[ "$query_count" -eq 0 ]]; then
  echo "No Porch-hom-ref nonsynonymous substitutions for $CHROM; skipping SIFT4G prediction."
  echo "done=$(date)"
  exit 0
fi

mkdir -p "$SIFT_OUTPUT"
subst_count=$(find "$SIFT_INPUT/sift4g_substitutions" -maxdepth 1 -type f | wc -l)
existing_pred_count=$(find "$SIFT_OUTPUT" -maxdepth 1 -name '*.SIFTprediction' 2>/dev/null | wc -l || true)
echo "substitution_files=$subst_count"
echo "existing_predictions=$existing_pred_count"

if [[ "$subst_count" -gt 0 && "$existing_pred_count" -ge $((subst_count * 90 / 100)) ]]; then
  echo "Existing SIFT4G predictions cover >=90% of substitution files; skipping rerun for $CHROM."
else
  set +e
  "$SIFT4G" \
    -q "$SIFT_INPUT/sift4g_query.primary_transcripts.fasta" \
    --subst "$SIFT_INPUT/sift4g_substitutions" \
    -d "$UNIREf" \
    --out "$SIFT_OUTPUT" \
    -t "${SLURM_CPUS_PER_TASK:-16}"
  sift_status=$?
  set -e
  echo "sift4g_exit_status=$sift_status"
fi

pred_count=$(find "$SIFT_OUTPUT" -maxdepth 1 -name '*.SIFTprediction' 2>/dev/null | wc -l || true)
echo "prediction_files=$pred_count"
if [[ "$subst_count" -gt 0 && "$pred_count" -eq 0 ]]; then
  echo "ERROR: SIFT4G produced no predictions for $CHROM despite $subst_count substitution files." >&2
  exit 13
fi

{
  printf 'chrom\tquery_transcripts\tsubstitution_files\tprediction_files\tstatus\n'
  printf '%s\t%s\t%s\t%s\t%s\n' "$CHROM" "$query_count" "$subst_count" "$pred_count" "ok_or_partial"
} > "$CHR_OUT/sift4g_prediction.done.tsv"

echo "done=$(date)"
find "$CHR_OUT" -maxdepth 3 -type f -printf '%p\t%s bytes\n' | sort | head -200 || true
exit 0
