#!/usr/bin/env bash
#SBATCH --job-name=sift4g_refalt
#SBATCH --partition=ycga
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --array=1-14%14
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/genetic_load_six_focal/logs/sift4g_refalt_%A_%a.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/genetic_load_six_focal/logs/sift4g_refalt_%A_%a.err

set -euo pipefail

ROOT=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
idx=$(printf "%02d" "${SLURM_ARRAY_TASK_ID}")
CHROM="Chr_${idx}"

SRC="$ROOT/genetic_load_six_focal/sift4g_six_focal_uniref100/by_chr/${CHROM}/sift_inputs/coding_variant_substitutions.tsv"
OUT="$ROOT/genetic_load_six_focal/sift4g_all_refalt_uniref100/by_chr/${CHROM}"
PROT=/gpfs/gibbs/project/coughlan/shared/genomes/ref/annotations/Mguttatusvar_IM62_797_v3.1.protein_primaryTranscriptOnly.fa.gz
UNIREf="$ROOT/genetic_load_six_focal/db/uniref100/uniref100.SIFT.fasta"
SIFT4G="$ROOT/tools/sift4g/bin/sift4g"

mkdir -p "$OUT/sift_inputs" "$OUT/sift4g_predictions" "$ROOT/genetic_load_six_focal/logs"

python "$ROOT/scripts/344_make_all_refalt_sift4g_inputs.py" \
  --variant-table "$SRC" \
  --protein-fasta "$PROT" \
  --outdir "$OUT/sift_inputs"

subst_count=$(find "$OUT/sift_inputs/sift4g_substitutions" -maxdepth 1 -name '*.subst' | wc -l)
if [[ "$subst_count" -eq 0 ]]; then
  echo "No nonsynonymous REF->ALT substitutions for $CHROM"
  printf 'chrom\tquery_transcripts\tsubstitution_files\tprediction_files\tstatus\n%s\t0\t0\t0\tno_substitutions\n' "$CHROM" > "$OUT/sift4g_refalt.done.tsv"
  exit 0
fi

"$SIFT4G" \
  -q "$OUT/sift_inputs/sift4g_query.primary_transcripts.fasta" \
  --subst "$OUT/sift_inputs/sift4g_substitutions" \
  -d "$UNIREf" \
  --out "$OUT/sift4g_predictions" \
  --threads "${SLURM_CPUS_PER_TASK}" || sift_status=$?

sift_status=${sift_status:-0}
pred_count=$(find "$OUT/sift4g_predictions" -maxdepth 1 -name '*.SIFTprediction' | wc -l)
query_count=$(grep -c '^>' "$OUT/sift_inputs/sift4g_query.primary_transcripts.fasta" || true)
status="complete"
if [[ "$pred_count" -eq 0 ]]; then
  status="no_predictions"
elif [[ "$pred_count" -lt "$subst_count" ]]; then
  status="partial_predictions"
fi

{
  printf 'chrom\tquery_transcripts\tsubstitution_files\tprediction_files\tsift4g_exit_status\tstatus\n'
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$CHROM" "$query_count" "$subst_count" "$pred_count" "$sift_status" "$status"
} > "$OUT/sift4g_refalt.done.tsv"

if [[ "$pred_count" -eq 0 ]]; then
  exit 13
fi
