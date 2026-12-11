#!/usr/bin/env bash
#SBATCH --job-name=tmix23_final
#SBATCH --partition=ycga
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=scripts/logs/treemix23_final_%j.out
#SBATCH --error=scripts/logs/treemix23_final_%j.err

set -euo pipefail

module load R-bundle-CRAN/2024.06-foss-2022b || true

BASE="${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}"
RUNROOT="${BASE}/treemix_23lineages_plusporch_rooted_fixed_m0"
OUTDIR="${RUNROOT}/summary"
RLIB="${BASE}/R_libs/R_4.4.1-foss-2022b"
export R_LIBS="${RLIB}:${R_LIBS:-}"
export R_LIBS_USER="${RLIB}"

cd "${BASE}"
mkdir -p "${RLIB}"

python3 scripts/185_summarize_treemix_fixed_m0.py \
  --runroot "${RUNROOT}" \
  --outdir "${OUTDIR}" \
  --m-min 1 \
  --m-max 15 \
  --target 10

Rscript scripts/187_summarize_treemix_fixed_m0_orchid_style.R "${OUTDIR}" 10

Rscript scripts/190_plot_treemix_final_bite_style.R "${OUTDIR}" /home/ps2327/BITE_1.2.0008.tar.gz
