#!/usr/bin/env bash
#SBATCH --job-name=ch4_iqtree_porch
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/ch4_iqtree_porch.%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/ch4_iqtree_porch.%j.err
#SBATCH --time=48:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=50
#SBATCH --mem=120G
#SBATCH --partition=ycga

set -euo pipefail

module load BCFtools
module load Python/3.12.3-GCCcore-13.3.0
module load Python-bundle-PyPI/2024.06-GCCcore-13.3.0
module load IQ-TREE/2.1.2-gompi-2020b

THREADS="${SLURM_CPUS_PER_TASK:-50}"
BASE="/home/ps2327/ycga_work/mimulus/ch4"
IN_VCF="${BASE}/inputs_4fold_ldpruned/vcfs/guttatus.filtered.4fold.qc.ldpruned.plusPorch.vcf.gz"
SITES="${BASE}/inputs_4fold_ldpruned/sites/guttatus.filtered.4fold.qc.ldpruned.sites.tsv"
OUTDIR="${BASE}/iqtree_plus_porch"
PREFIX="${OUTDIR}/guttatus_4fold_ldpruned_plusPorch"
VCF_EXACT="${PREFIX}.same_sites_as_pca_fastmixture.vcf.gz"
MODEL="TVM+F+I+R9"
OUTGROUP="Porch"

mkdir -p "${OUTDIR}"
cd "${OUTDIR}"

echo "==> Keeping the exact LD-pruned SNP coordinates used for PCA/fastmixture"
bcftools view \
  --threads "${THREADS}" \
  -R "${SITES}" \
  -Oz -o "${VCF_EXACT}" \
  "${IN_VCF}"
bcftools index --threads "${THREADS}" -f "${VCF_EXACT}"

SAMPLE_COUNT="$(bcftools query -l "${VCF_EXACT}" | wc -l)"
SITE_COUNT="$(bcftools view --threads "${THREADS}" -H "${VCF_EXACT}" | wc -l)"
PORCH_COUNT="$(bcftools query -l "${VCF_EXACT}" | awk '$0 == "Porch" {n++} END {print n+0}')"

echo "Samples: ${SAMPLE_COUNT}"
echo "Sites:   ${SITE_COUNT}"
echo "Porch:   ${PORCH_COUNT}"

if [[ "${SAMPLE_COUNT}" -ne 668 ]]; then
  echo "ERROR: expected 668 samples for IQ-TREE plus Porch, found ${SAMPLE_COUNT}" >&2
  exit 1
fi
if [[ "${PORCH_COUNT}" -ne 1 ]]; then
  echo "ERROR: expected sample named Porch in IQ-TREE VCF" >&2
  exit 1
fi

echo "==> Converting VCF to FASTA for IQ-TREE"
python ~/software/vcf2phylip-master/vcf2phylip.py \
  -i "${VCF_EXACT}" \
  -m 0 \
  -n \
  -f

ALIGN_BASE="$(basename "${VCF_EXACT}" .vcf.gz)"
if [[ -f "${ALIGN_BASE}.min0.fasta" ]]; then
  ALIGN="${ALIGN_BASE}.min0.fasta"
elif [[ -f "${ALIGN_BASE}.min0.phy" ]]; then
  ALIGN="${ALIGN_BASE}.min0.phy"
else
  echo "ERROR: vcf2phylip output not found for ${ALIGN_BASE}" >&2
  exit 1
fi

echo "==> Running IQ-TREE with Porch as the outgroup"
iqtree \
  -s "${ALIGN}" \
  -nt "${THREADS}" \
  -bb 1000 \
  -m "${MODEL}" \
  -o "${OUTGROUP}" \
  -pre "${PREFIX}" \
  -redo

echo "==> Writing explicitly rooted Newick copies"
python - "${PREFIX}.contree" "${PREFIX}.rooted_porch.contree" "${PREFIX}.treefile" "${PREFIX}.rooted_porch.treefile" "${OUTGROUP}" <<'PY'
import io
import sys
from pathlib import Path
from Bio import Phylo

contree_in, contree_out, treefile_in, treefile_out, outgroup = map(Path, sys.argv[1:6])

for in_path, out_path in [(contree_in, contree_out), (treefile_in, treefile_out)]:
    tree = Phylo.read(io.StringIO(in_path.read_text()), "newick")
    tips = {term.name for term in tree.get_terminals()}
    if str(outgroup) not in tips:
        raise SystemExit(f"Outgroup {outgroup} not found in {in_path}")
    tree.root_with_outgroup(str(outgroup))
    tree.ladderize()
    Phylo.write(tree, out_path, "newick")
    print(f"wrote {out_path}")
PY

echo "Done."
