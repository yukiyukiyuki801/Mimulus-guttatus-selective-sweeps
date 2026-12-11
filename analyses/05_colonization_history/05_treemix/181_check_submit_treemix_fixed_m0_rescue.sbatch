#!/usr/bin/env bash
#SBATCH --job-name=tmix23_check
#SBATCH --partition=ycga
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=scripts/logs/treemix23_check_%j.out
#SBATCH --error=scripts/logs/treemix23_check_%j.err

set -euo pipefail

BASE="${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}"
RUNROOT="${BASE}/treemix_23lineages_plusporch_rooted_fixed_m0"
M_MIN="${M_MIN:-1}"
M_MAX="${M_MAX:-15}"
TARGET="${TARGET:-10}"
MAX_ROUND="${MAX_ROUND:-10}"
ROUND="${ROUND:-1}"
RESCUE_TIME="${RESCUE_TIME:-08:00:00}"
RESCUE_CONCURRENCY="${RESCUE_CONCURRENCY:-4}"

cd "${BASE}"

mkdir -p "${RUNROOT}/metadata/rescue_plans" "${BASE}/scripts/logs"
PLAN="${RUNROOT}/metadata/rescue_plans/treemix_fixed_m0_rescue_round${ROUND}.tsv"
ATTEMPT="rescue${ROUND}"

n_missing=$(python scripts/179_plan_treemix_fixed_m0_rescue.py \
  --runroot "${RUNROOT}" \
  --out "${PLAN}" \
  --m-min "${M_MIN}" \
  --m-max "${M_MAX}" \
  --target "${TARGET}" \
  --attempt "${ATTEMPT}")

echo "TreeMix rescue round ${ROUND}: planned ${n_missing} missing runs"
cat "${PLAN%.tsv}.summary.tsv"

if [[ "${n_missing}" == "0" ]]; then
  echo "All m values have at least ${TARGET} valid runs. No rescue submitted."
  FINAL_SCRIPT="${FINAL_SCRIPT:-scripts/186_summarize_treemix_fixed_m0.sbatch}"
  if [[ -s "${FINAL_SCRIPT}" ]]; then
    final_jid=$(sbatch --parsable "${FINAL_SCRIPT}")
    echo "Submitted final TreeMix summary job ${final_jid}"
  else
    echo "Final TreeMix summary script not found: ${FINAL_SCRIPT}; no final job submitted." >&2
  fi
  exit 0
fi

if (( ROUND >= MAX_ROUND )); then
  echo "Reached MAX_ROUND=${MAX_ROUND}; not submitting another rescue." >&2
  exit 1
fi

rescue_jid=$(sbatch --parsable \
  --array="1-${n_missing}%${RESCUE_CONCURRENCY}" \
  --time="${RESCUE_TIME}" \
  --export=ALL,PLAN="${PLAN}" \
  scripts/180_run_treemix_fixed_m0_rescue_array.sbatch)

echo "Submitted TreeMix rescue array ${rescue_jid}"

next_round=$((ROUND + 1))
check_jid=$(sbatch --parsable \
  --dependency=afterany:${rescue_jid} \
  --export=ALL,ROUND="${next_round}",MAX_ROUND="${MAX_ROUND}",M_MIN="${M_MIN}",M_MAX="${M_MAX}",TARGET="${TARGET}",RESCUE_TIME="${RESCUE_TIME}",RESCUE_CONCURRENCY="${RESCUE_CONCURRENCY}" \
  scripts/181_check_submit_treemix_fixed_m0_rescue.sbatch)

echo "Submitted next TreeMix rescue checker ${check_jid} afterany:${rescue_jid}"
