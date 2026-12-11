#!/usr/bin/env bash
#SBATCH --job-name=ld6_popld_snpable
#SBATCH --partition=ycga
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --array=1-84%12
#SBATCH --output=scripts/logs/%x_%A_%a.out
#SBATCH --error=scripts/logs/%x_%A_%a.err

set -euo pipefail

BASE=${BASE:-/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4}
OUT=${OUT:-${BASE}/selection_scans/ld_decay_six_focal_poplddecay_snpable_filtered}
POPLD=${POPLD:-/home/ps2327/miniconda3/bin/PopLDdecay}
MAXDIST_KB=${MAXDIST_KB:-300}
MAF=${MAF:-0.05}
MISS=${MISS:-0.50}
HET=${HET:-0.88}
CONTIGS=(Chr_01 Chr_02 Chr_03 Chr_04 Chr_05 Chr_06 Chr_07 Chr_08 Chr_09 Chr_10 Chr_11 Chr_12 Chr_13 Chr_14)
FOCAL_GROUPS=(coast_anc_node997 coast_der_node1057 north_anc_node672 north_der_node968 south_anc_node1145_noSCH south_der_node1194)

task=$((SLURM_ARRAY_TASK_ID - 1))
gidx=$((task / 14))
cidx=$((task % 14))
GROUP=${FOCAL_GROUPS[$gidx]}
CHR=${CONTIGS[$cidx]}

mkdir -p "${OUT}"/{by_chr,logs} "${BASE}/scripts/logs"

VCF=${OUT}/vcf/by_chr/six_focal.${CHR}.variant_only.no_maf.snpable_filtered.vcf.gz
SUBPOP=${BASE}/selection_scans/six_focal_groups/samples/${GROUP}.samples.txt
PREFIX=${OUT}/by_chr/${GROUP}.${CHR}.max${MAXDIST_KB}kb.maf${MAF}.miss${MISS}

[[ -s "${POPLD}" ]] || { echo "Missing PopLDdecay: ${POPLD}" >&2; exit 1; }
[[ -s "${VCF}" && ( -s "${VCF}.csi" || -s "${VCF}.tbi" ) ]] || { echo "Missing indexed VCF: ${VCF}" >&2; exit 1; }
[[ -s "${SUBPOP}" ]] || { echo "Missing subpop sample file: ${SUBPOP}" >&2; exit 1; }

rm -f "${PREFIX}.stat" "${PREFIX}.stat.gz" "${PREFIX}.log" "${PREFIX}.filter.gz"

"${POPLD}" \
  -InVCF "${VCF}" \
  -SubPop "${SUBPOP}" \
  -OutStat "${PREFIX}" \
  -MaxDist "${MAXDIST_KB}" \
  -MAF "${MAF}" \
  -Miss "${MISS}" \
  -Het "${HET}" \
  -OutFilterSNP \
  > "${PREFIX}.log" 2>&1

ls -lh "${PREFIX}"* || true
