#!/usr/bin/env bash
#SBATCH --job-name=tmix23_tf0
#SBATCH --partition=ycga
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --array=1-150%20
#SBATCH --output=scripts/logs/treemix23_fixedm0_%A_%a.out
#SBATCH --error=scripts/logs/treemix23_fixedm0_%A_%a.err

set -euo pipefail

module load TreeMix || true

BASE="/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"
INPUT_ROOT="${BASE}/treemix_23lineages_plusporch_rooted"
RUNROOT="${BASE}/treemix_23lineages_plusporch_rooted_fixed_m0"
INFILE="${INPUT_ROOT}/inputs/guttatus_23lineages_plusporch.4fold_qc_ldpruned.treemix.gz"
FIXED_TREE="${RUNROOT}/metadata/fixed_m0_topology_from_unconstrained_rep6_k96.tree"
M_MIN="${M_MIN:-1}"
M_MAX="${M_MAX:-15}"
N_REP="${N_REP:-10}"
META="${RUNROOT}/metadata/treemix23_porch_fixed_m0_m${M_MIN}_to_m${M_MAX}_${N_REP}rep_randomK.tsv"

if [[ ! -s "${INFILE}" ]]; then
  echo "Missing TreeMix input: ${INFILE}" >&2
  exit 2
fi
if [[ ! -s "${FIXED_TREE}" ]]; then
  echo "Missing fixed m=0 topology: ${FIXED_TREE}" >&2
  exit 2
fi

task_index=$((SLURM_ARRAY_TASK_ID - 1))
m=$((M_MIN + task_index / N_REP))
rep=$((task_index % N_REP + 1))

if (( m > M_MAX )); then
  echo "Task ${SLURM_ARRAY_TASK_ID} is outside requested m range ${M_MIN}-${M_MAX} with ${N_REP} reps"
  exit 0
fi

seed=$((20260608 + m * 9973 + rep * 7919))
k=$(( (seed ^ (seed >> 7) ^ (seed << 3)) % 100 + 1 ))
if (( k < 1 )); then
  k=$((k + 100))
fi

OUTDIR="${RUNROOT}/results/m${m}/rep${rep}_k${k}"
mkdir -p "${OUTDIR}" "${RUNROOT}/metadata" "${BASE}/scripts/logs"

{
  flock 9
  if [[ ! -s "${META}" ]]; then
    printf "array_job_id\tarray_task_id\tm\trep\tk\tseed\tfixed_tree\tout_prefix\n" > "${META}"
  fi
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "${SLURM_ARRAY_JOB_ID:-NA}" "${SLURM_ARRAY_TASK_ID}" "${m}" "${rep}" "${k}" "${seed}" "${FIXED_TREE}" "${OUTDIR}/treemix.m${m}.rep${rep}.k${k}.fixed_m0"
} 9>"${META}.lock"

treemix \
  -i "${INFILE}" \
  -o "${OUTDIR}/treemix.m${m}.rep${rep}.k${k}.fixed_m0" \
  -root Porch \
  -global \
  -m "${m}" \
  -k "${k}" \
  -tf "${FIXED_TREE}" \
  -se \
  -seed "${seed}"

test -s "${OUTDIR}/treemix.m${m}.rep${rep}.k${k}.fixed_m0.llik"
gzip -t "${OUTDIR}/treemix.m${m}.rep${rep}.k${k}.fixed_m0.treeout.gz"
