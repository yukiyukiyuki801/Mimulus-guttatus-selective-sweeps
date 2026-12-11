#!/usr/bin/env bash
#SBATCH --job-name=gea55_omega
#SBATCH --output=scripts/logs/gea55_omega_%j.out
#SBATCH --error=scripts/logs/gea55_omega_%j.err
#SBATCH --cpus-per-task=30
#SBATCH --mem=80G
#SBATCH --time=12:00:00
#SBATCH --partition=ycga,scavenge

set -euo pipefail

BASE=${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}
WORK=${WORK:-${BASE}/gea_baypass_55pop_genomewide_filtered_snps}
GFILE=${GFILE:-${WORK}/omega/gea55_genomewide_filtered_snps.omega_subset.geno}
OUTPREFIX=${OUTPREFIX:-${WORK}/omega/core_omega_subset}
NPOP=${NPOP:-55}
THREADS=${SLURM_CPUS_PER_TASK:-30}
NVAL=${NVAL:-1000}
THIN=${THIN:-20}
BURNIN=${BURNIN:-5000}
NPILOT=${NPILOT:-20}
PILOTLENGTH=${PILOTLENGTH:-500}

mkdir -p "${WORK}/omega" "${BASE}/scripts/logs"
command -v g_baypass >/dev/null || { echo "g_baypass not found on PATH" >&2; exit 127; }
[[ -s "${GFILE}" ]] || { echo "missing omega genotype subset: ${GFILE}" >&2; exit 2; }

g_baypass \
  -npop "${NPOP}" \
  -gfile "${GFILE}" \
  -outprefix "${OUTPREFIX}" \
  -nthreads "${THREADS}" \
  -nval "${NVAL}" \
  -thin "${THIN}" \
  -burnin "${BURNIN}" \
  -npilot "${NPILOT}" \
  -pilotlength "${PILOTLENGTH}"
