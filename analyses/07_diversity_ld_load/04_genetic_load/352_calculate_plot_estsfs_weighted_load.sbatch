#!/usr/bin/env bash
#SBATCH --job-name=estsfs_loadsum
#SBATCH --partition=ycga
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/genetic_load_six_focal/logs/estsfs_loadsum_%j.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/genetic_load_six_focal/logs/estsfs_loadsum_%j.err

set -euo pipefail

ROOT=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
BASE="$ROOT/genetic_load_six_focal/sift4g_all_refalt_uniref100"
POPMAP="$ROOT/selection_scans/six_focal_groups/samples/final_six_focal_groups.popmap.tsv"
LOAD="$BASE/load_estsfs_weighted"
mkdir -p "$LOAD/tables" "$LOAD/plots" "$ROOT/genetic_load_six_focal/logs"

for tier in unmasked snpable_masked; do
  if [[ "$tier" == "unmasked" ]]; then
    vcf_pattern="$ROOT/smcpp_runs/smcpp_six_focal_variant_mask/vcf/by_chr/six_focal.{chrom}.variant_only.no_maf.vcf.gz"
  else
    vcf_pattern="$ROOT/selection_scans/ld_decay_six_focal_poplddecay_snpable_filtered/vcf/by_chr/six_focal.{chrom}.variant_only.no_maf.snpable_filtered.vcf.gz"
  fi
  python "$ROOT/scripts/351_calculate_estsfs_weighted_load.py" \
    --tier "$tier" \
    --annotation-pattern "$BASE/by_chr/{chrom}/{chrom}.coding_variant_refalt_sift_annotations.tsv" \
    --posterior-pattern "$BASE/estsfs/${tier}/{chrom}/{chrom}.${tier}.estsfs_posterior.tsv" \
    --vcf-pattern "$vcf_pattern" \
    --popmap "$POPMAP" \
    --out-prefix "$LOAD/tables/six_focal.${tier}.sift4g_refalt_estsfs_weighted"
done

module load R-bundle-CRAN/2024.06-foss-2022b
Rscript "$ROOT/scripts/342_plot_sift4g_porch_polarized_load.R" \
  "$LOAD/tables/six_focal.unmasked.sift4g_refalt_estsfs_weighted" \
  "$LOAD/plots/unmasked"
Rscript "$ROOT/scripts/342_plot_sift4g_porch_polarized_load.R" \
  "$LOAD/tables/six_focal.snpable_masked.sift4g_refalt_estsfs_weighted" \
  "$LOAD/plots/snpable_masked"

echo "tables=$LOAD/tables"
echo "plots=$LOAD/plots"
