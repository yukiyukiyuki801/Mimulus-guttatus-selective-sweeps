#!/usr/bin/env bash
#SBATCH --job-name=tmix23_rescue
#SBATCH --partition=ycga
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=scripts/logs/treemix23_rescue_%A_%a.out
#SBATCH --error=scripts/logs/treemix23_rescue_%A_%a.err

set -euo pipefail

module load TreeMix || true

BASE="${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}"
INPUT_ROOT="${BASE}/treemix_23lineages_plusporch_rooted"
RUNROOT="${BASE}/treemix_23lineages_plusporch_rooted_fixed_m0"
INFILE="${INPUT_ROOT}/inputs/guttatus_23lineages_plusporch.4fold_qc_ldpruned.treemix.gz"
FIXED_TREE="${RUNROOT}/metadata/fixed_m0_topology_from_unconstrained_rep6_k96.tree"
PLAN="${PLAN:?PLAN is required}"
META="${RUNROOT}/metadata/treemix23_porch_fixed_m0_rescue.tsv"

if [[ ! -s "${PLAN}" ]]; then
  echo "Missing rescue plan: ${PLAN}" >&2
  exit 2
fi
if [[ ! -s "${INFILE}" ]]; then
  echo "Missing TreeMix input: ${INFILE}" >&2
  exit 2
fi
if [[ ! -s "${FIXED_TREE}" ]]; then
  echo "Missing fixed m=0 topology: ${FIXED_TREE}" >&2
  exit 2
fi

line=$(awk -F'\t' -v task="${SLURM_ARRAY_TASK_ID:?}" 'NR>1 && $1==task {print; exit}' "${PLAN}")
if [[ -z "${line}" ]]; then
  echo "Task ${SLURM_ARRAY_TASK_ID} not found in ${PLAN}; exiting"
  exit 0
fi

IFS=$'\t' read -r task_id m rescue_index k seed outdir outprefix <<< "${line}"
mkdir -p "${outdir}" "${RUNROOT}/metadata" "${BASE}/scripts/logs"

{
  flock 9
  if [[ ! -s "${META}" ]]; then
    printf "array_job_id\tarray_task_id\tm\trescue_index\tk\tseed\tfixed_tree\tout_prefix\tplan\n" > "${META}"
  fi
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "${SLURM_ARRAY_JOB_ID:-NA}" "${SLURM_ARRAY_TASK_ID}" "${m}" "${rescue_index}" "${k}" "${seed}" "${FIXED_TREE}" "${outprefix}" "${PLAN}"
} 9>"${META}.lock"

treemix \
  -i "${INFILE}" \
  -o "${outprefix}" \
  -root Porch \
  -global \
  -m "${m}" \
  -k "${k}" \
  -tf "${FIXED_TREE}" \
  -se \
  -seed "${seed}"

test -s "${outprefix}.llik"
gzip -t "${outprefix}.treeout.gz"
