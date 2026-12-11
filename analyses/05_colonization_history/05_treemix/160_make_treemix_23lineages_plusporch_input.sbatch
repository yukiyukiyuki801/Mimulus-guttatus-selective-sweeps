#!/usr/bin/env bash
#SBATCH --job-name=tmix_input23
#SBATCH --partition=ycga
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=scripts/logs/treemix_input23_%j.out
#SBATCH --error=scripts/logs/treemix_input23_%j.err

set -euo pipefail

BASE="/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"
OUTDIR="${BASE}/treemix_23lineages_plusporch_rooted"
mkdir -p "${OUTDIR}/inputs" "${OUTDIR}/metadata" "${BASE}/scripts/logs"

python3 "${BASE}/scripts/159_make_treemix_23lineages_plusporch_input.py" \
  --vcf "${BASE}/inputs_4fold_ldpruned/vcfs/guttatus.filtered.4fold.qc.ldpruned.plusPorch.vcf.gz" \
  --annotation "${BASE}/iqtree_plus_porch/clade_annotation/herodotools_lineages/iqtree_herodotools_sample_lineage_annotation.tsv" \
  --out "${OUTDIR}/inputs/guttatus_23lineages_plusporch.4fold_qc_ldpruned.treemix.gz" \
  --popmap "${OUTDIR}/metadata/guttatus_23lineages_plusporch.popmap.tsv" \
  --sample-summary "${OUTDIR}/metadata/guttatus_23lineages_plusporch.sample_counts.tsv" \
  --site-summary "${OUTDIR}/metadata/guttatus_23lineages_plusporch.treemix_input_summary.tsv" \
  --require-all-pops-called

gzip -t "${OUTDIR}/inputs/guttatus_23lineages_plusporch.4fold_qc_ldpruned.treemix.gz"
