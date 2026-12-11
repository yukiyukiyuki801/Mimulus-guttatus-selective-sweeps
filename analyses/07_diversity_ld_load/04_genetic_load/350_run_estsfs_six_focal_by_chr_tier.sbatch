#!/usr/bin/env bash
#SBATCH --job-name=estsfs_load6
#SBATCH --partition=ycga
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --array=1-28%28
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/genetic_load_six_focal/logs/estsfs_load6_%A_%a.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/genetic_load_six_focal/logs/estsfs_load6_%A_%a.err

set -euo pipefail

ROOT=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
task=${SLURM_ARRAY_TASK_ID}
chrom_idx=$(( (task - 1) / 2 + 1 ))
tier_idx=$(( (task - 1) % 2 ))
CHROM=$(printf "Chr_%02d" "$chrom_idx")
if [[ "$tier_idx" -eq 0 ]]; then
  TIER="unmasked"
  VCF="$ROOT/smcpp_runs/smcpp_six_focal_variant_mask/vcf/by_chr/six_focal.${CHROM}.variant_only.no_maf.vcf.gz"
else
  TIER="snpable_masked"
  VCF="$ROOT/selection_scans/ld_decay_six_focal_poplddecay_snpable_filtered/vcf/by_chr/six_focal.${CHROM}.variant_only.no_maf.snpable_filtered.vcf.gz"
fi

ANNOT="$ROOT/genetic_load_six_focal/sift4g_all_refalt_uniref100/by_chr/${CHROM}/${CHROM}.coding_variant_refalt_sift_annotations.tsv"
OUTGROUP="$ROOT/genetic_load_six_focal/sift4g_six_focal_uniref100/outgroup/Porch.${CHROM}.allSites.vcf.gz"
POPMAP="$ROOT/selection_scans/six_focal_groups/samples/final_six_focal_groups.popmap.tsv"
OUT="$ROOT/genetic_load_six_focal/sift4g_all_refalt_uniref100/estsfs/${TIER}/${CHROM}"
CONFIG="$OUT/config-rate6-one-outgroup.txt"
SEED="$OUT/seedfile.txt"
mkdir -p "$OUT/outputs" "$OUT/logs" "$ROOT/genetic_load_six_focal/logs"

python "$ROOT/scripts/348_prepare_estsfs_inputs.py" \
  --chrom "$CHROM" \
  --tier "$TIER" \
  --annotation "$ANNOT" \
  --vcf "$VCF" \
  --outgroup-vcf "$OUTGROUP" \
  --popmap "$POPMAP" \
  --outdir "$OUT"

cat > "$CONFIG" <<'EOF'
n_outgroup 1
model 2
nrandom 10
EOF
printf '%s\n' "$((7300000 + task))" > "$SEED"

module load GSL/2.8-GCC-13.3.0
EST="$ROOT/tools/est-sfs-release-2.04/est-sfs"

shopt -s nullglob
for inp in "$OUT"/inputs/${CHROM}.${TIER}.n*.estsfs_input.txt; do
  base=$(basename "$inp" .estsfs_input.txt)
  n_tag=$(echo "$base" | awk -F. '{print $3}')
  "$EST" \
    "$CONFIG" \
    "$inp" \
    "$SEED" \
    "$OUT/outputs/${CHROM}.${TIER}.${n_tag}.sfs.txt" \
    "$OUT/outputs/${CHROM}.${TIER}.${n_tag}.p_anc.txt" \
    0 \
    > "$OUT/logs/${CHROM}.${TIER}.${n_tag}.estsfs.stdout.txt" \
    2> "$OUT/logs/${CHROM}.${TIER}.${n_tag}.estsfs.stderr.txt"
done

python "$ROOT/scripts/349_collect_estsfs_posteriors.py" \
  --chrom "$CHROM" \
  --tier "$TIER" \
  --estsfs-dir "$OUT" \
  --out "$OUT/${CHROM}.${TIER}.estsfs_posterior.tsv"

echo "posterior=$OUT/${CHROM}.${TIER}.estsfs_posterior.tsv"
