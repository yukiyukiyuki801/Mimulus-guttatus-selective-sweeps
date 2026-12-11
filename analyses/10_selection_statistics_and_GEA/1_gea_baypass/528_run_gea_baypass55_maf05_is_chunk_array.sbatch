#!/usr/bin/env bash
#SBATCH --job-name=gea55_m05is
#SBATCH --output=scripts/logs/gea55_m05is_%A_%a.out
#SBATCH --error=scripts/logs/gea55_m05is_%A_%a.err
#SBATCH --array=1-3
#SBATCH --cpus-per-task=30
#SBATCH --mem=80G
#SBATCH --time=06:00:00
#SBATCH --partition=ycga,scavenge

set -euo pipefail

BASE=${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}
WORK=${WORK:-${BASE}/gea_baypass_55pop_maf05_is}
PREFIX=${PREFIX:-gea55_genomewide_filtered_snps_maf05}
MANIFEST=${MANIFEST:-${WORK}/chunks/${PREFIX}.chunk_manifest.tsv}
ENV_DIR=${ENV_DIR:-${BASE}/gea_baypass_55pop_genomewide_filtered_snps/env_pca/single_pc}
OMEGA_FILE=${OMEGA_FILE:-${BASE}/gea_baypass_55pop_genomewide_filtered_snps/omega_4fold1M/core_baypassIndex_4foldOverlap_all589818_ycga_mat_omega.out}
OUT_DIR=${OUT_DIR:-${WORK}/baypass_runs}
NPOP=${NPOP:-55}
THREADS=${SLURM_CPUS_PER_TASK:-30}
SEED=${SEED:-20260723}

mkdir -p "${OUT_DIR}" "${BASE}/scripts/logs"
command -v g_baypass >/dev/null || { echo "g_baypass not found on PATH" >&2; exit 127; }
[[ -s "${MANIFEST}" ]] || { echo "missing chunk manifest: ${MANIFEST}" >&2; exit 2; }
[[ -s "${OMEGA_FILE}" ]] || { echo "missing omega file: ${OMEGA_FILE}" >&2; exit 2; }

n_chunks=$(awk 'NR>1{n++} END{print n+0}' "${MANIFEST}")
task_id=${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}
pc=$(( (task_id - 1) / n_chunks + 1 ))
chunk_id=$(( (task_id - 1) % n_chunks + 1 ))
if (( pc < 1 || pc > 3 )); then
  echo "task ${task_id} maps outside PC1-PC3 for n_chunks=${n_chunks}" >&2
  exit 2
fi

row=$(awk -F'\t' -v id="${chunk_id}" 'NR>1 && $1==id{print; exit}' "${MANIFEST}")
[[ -n "${row}" ]] || { echo "no manifest row for chunk ${chunk_id}" >&2; exit 2; }
gfile=$(awk -F'\t' '{print $5}' <<<"${row}")
[[ -s "${gfile}" ]] || { echo "missing chunk genotype file: ${gfile}" >&2; exit 2; }

env_file="${ENV_DIR}/PC${pc}.txt"
[[ -s "${env_file}" ]] || { echo "missing env file: ${env_file}" >&2; exit 2; }

chunk_tag=$(printf "chunk_%05d" "${chunk_id}")
pc_dir="${OUT_DIR}/PC${pc}"
mkdir -p "${pc_dir}"
outprefix="${pc_dir}/${PREFIX}.${chunk_tag}.PC${pc}.is"

g_baypass \
  -npop "${NPOP}" \
  -gfile "${gfile}" \
  -efile "${env_file}" \
  -scalecov \
  -omegafile "${OMEGA_FILE}" \
  -outprefix "${outprefix}" \
  -nthreads "${THREADS}" \
  -seed "${SEED}"
