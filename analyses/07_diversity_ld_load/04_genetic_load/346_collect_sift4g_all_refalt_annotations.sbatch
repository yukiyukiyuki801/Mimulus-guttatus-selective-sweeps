#!/usr/bin/env bash
#SBATCH --job-name=sift4g_refalt_collect
#SBATCH --partition=ycga
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/genetic_load_six_focal/logs/sift4g_refalt_collect_%j.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/genetic_load_six_focal/logs/sift4g_refalt_collect_%j.err

set -euo pipefail

ROOT=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
OLD="$ROOT/genetic_load_six_focal/sift4g_six_focal_uniref100"
OUT="$ROOT/genetic_load_six_focal/sift4g_all_refalt_uniref100"
SUMMARY="$OUT/summary"
mkdir -p "$SUMMARY" "$ROOT/genetic_load_six_focal/logs"

combined="$SUMMARY/six_focal.coding_variant_refalt_sift_annotations.all_chr.tsv"
completion="$SUMMARY/sift4g_refalt_completion_by_chr.tsv"
rm -f "$combined"
printf 'chrom\tquery_transcripts\tsubstitution_files\tprediction_files\tsift4g_exit_status\tstatus\n' > "$completion"

for idx in $(seq -w 1 14); do
  chrom="Chr_${idx}"
  chr_out="$OUT/by_chr/${chrom}"
  variant_table="$OLD/by_chr/${chrom}/sift_inputs/coding_variant_substitutions.tsv"
  sift_root="$chr_out/sift4g_predictions"
  chr_annot="$chr_out/${chrom}.coding_variant_refalt_sift_annotations.tsv"
  if [[ -s "$chr_out/sift4g_refalt.done.tsv" ]]; then
    awk 'NR==2{print}' "$chr_out/sift4g_refalt.done.tsv" >> "$completion"
  else
    printf '%s\t0\t0\t0\tNA\tmissing_done\n' "$chrom" >> "$completion"
  fi
  python "$ROOT/scripts/347_collect_refalt_sift_predictions.py" \
    --variant-table "$variant_table" \
    --sift-root "$sift_root" \
    --out "$chr_annot"
  if [[ ! -s "$combined" ]]; then
    cat "$chr_annot" > "$combined"
  else
    tail -n +2 "$chr_annot" >> "$combined"
  fi
done

echo "completion=$completion"
echo "combined=$combined"
wc -l "$completion" "$combined"
