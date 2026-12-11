#!/bin/bash
#SBATCH --job-name=smcpp_mask
#SBATCH --partition=day
#SBATCH --time=1-00:00:00
#SBATCH --cpus-per-task=30
#SBATCH --mem=96G
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/%x_%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/%x_%j.err

set -euo pipefail

module purge
module load BWA/0.7.17-GCCcore-12.2.0
module load SAMtools/1.21-GCC-12.2.0
module load BEDTools/2.30.0-GCCcore-10.2.0

BASE=/home/ps2327/ycga_work/mimulus/ch4
REF=/home/ps2327/ycga_work/mimulus/Mimulus_guttatus_var_IM62_v3.mainGenome.fasta
OUT=${BASE}/smcpp_runs/smcpp_final/mask
K=${K:-80}
THREADS=${SLURM_CPUS_PER_TASK:-30}

mkdir -p "${OUT}" "${BASE}/scripts/logs"

if [[ ! -s "${REF}.fai" ]]; then
  samtools faidx "${REF}"
fi

if [[ ! -s "${REF}.bwt" ]]; then
  bwa index "${REF}"
fi

KMER_FA=${OUT}/Mimulus_guttatus_var_IM62_v3.splitfa_k${K}.fa
SAI=${OUT}/Mimulus_guttatus_var_IM62_v3.splitfa_k${K}.sai
SAM=${OUT}/Mimulus_guttatus_var_IM62_v3.splitfa_k${K}.sam
MASK_RAW=${OUT}/Mimulus_guttatus_var_IM62_v3.snpable_k${K}.missing.raw.bed
MASK=${OUT}/Mimulus_guttatus_var_IM62_v3.snpable_k${K}.missing.sorted.merged.bed

if [[ ! -s "${KMER_FA}" ]]; then
  splitfa "${REF}" "${K}" > "${KMER_FA}"
fi

if [[ ! -s "${SAI}" ]]; then
  bwa aln -t "${THREADS}" "${REF}" "${KMER_FA}" > "${SAI}"
fi

if [[ ! -s "${SAM}" ]]; then
  bwa samse "${REF}" "${SAI}" "${KMER_FA}" > "${SAM}"
fi

python3 "${BASE}/scripts/make_missing_mask_from_snpable_sam.py" \
  --sam "${SAM}" \
  --fai "${REF}.fai" \
  --k "${K}" \
  --out-bed "${MASK_RAW}"

bedtools sort -i "${MASK_RAW}" | bedtools merge -i - > "${MASK}"

{
  echo -e "reference\t${REF}"
  echo -e "k\t${K}"
  echo -e "mask_bed\t${MASK}"
  echo -e "masked_bp\t$(awk '{s += $3 - $2} END {print s+0}' "${MASK}")"
  echo -e "genome_bp\t$(awk '{s += $2} END {print s+0}' "${REF}.fai")"
} > "${OUT}/snpable_k${K}.mask_summary.tsv"

echo "SMC++ SNPable-style missing mask ready: ${MASK}"
