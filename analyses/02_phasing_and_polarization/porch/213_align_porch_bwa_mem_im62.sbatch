#!/usr/bin/env bash
#SBATCH --job-name=align_porch
#SBATCH --partition=ycga
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/align_porch.%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/align_porch.%j.err

set -euo pipefail

BASE_DIR="/home/ps2327/ycga_work/mimulus/ch4"
REF="/gpfs/gibbs/project/coughlan/shared/genomes/ref/Mimulus_guttatus_var_IM62_v3.mainGenome.fasta"
R1="/gpfs/gibbs/project/coughlan/shared/genomes/samples/Porch/Unaligned/Porch_A22F273LT3_L006_R1_001.fastq.gz"
R2="/gpfs/gibbs/project/coughlan/shared/genomes/samples/Porch/Unaligned/Porch_A22F273LT3_L006_R2_001.fastq.gz"
OUT_DIR="${BASE_DIR}/iqtree_ortholog_validation/porch_alignment"
TMP_DIR="${OUT_DIR}/tmp"
THREADS="${SLURM_CPUS_PER_TASK:-12}"

module load BWA/0.7.17-GCCcore-12.2.0
module load SAMtools/1.21-GCC-13.3.0

mkdir -p "${OUT_DIR}" "${TMP_DIR}" "${BASE_DIR}/scripts/logs"

if [[ ! -s "${REF}.bwt" || ! -s "${REF}.fai" ]]; then
  echo "Missing BWA/samtools reference indexes for ${REF}" >&2
  exit 1
fi
if [[ ! -s "${R1}" || ! -s "${R2}" ]]; then
  echo "Missing Porch FASTQs" >&2
  exit 1
fi

RAW_BAM="${TMP_DIR}/Porch.bwa_mem.raw.name_sorted.bam"
FIXMATE_BAM="${TMP_DIR}/Porch.bwa_mem.fixmate.bam"
COORD_BAM="${TMP_DIR}/Porch.bwa_mem.coord_sorted.bam"
DEDUP_BAM="${TMP_DIR}/Porch.bwa_mem.sorted_dedup.bam"
FINAL_BAM="${OUT_DIR}/Porch_clean_q20_sorted_dedup_abra2.bam"

bwa mem \
  -t "${THREADS}" \
  -R '@RG\tID:Porch_A22F273LT3_L006\tSM:Porch\tPL:ILLUMINA\tLB:Porch\tPU:A22F273LT3.L006' \
  "${REF}" "${R1}" "${R2}" \
  | samtools sort -@ "${THREADS}" -n -T "${TMP_DIR}/Porch.name" -o "${RAW_BAM}" -

samtools fixmate -@ "${THREADS}" -m "${RAW_BAM}" "${FIXMATE_BAM}"
samtools sort -@ "${THREADS}" -T "${TMP_DIR}/Porch.coord" -o "${COORD_BAM}" "${FIXMATE_BAM}"
samtools markdup -@ "${THREADS}" -r "${COORD_BAM}" "${DEDUP_BAM}"
samtools view -@ "${THREADS}" -b -q 20 -o "${FINAL_BAM}" "${DEDUP_BAM}"
samtools index -@ "${THREADS}" "${FINAL_BAM}"

samtools flagstat -@ "${THREADS}" "${FINAL_BAM}" > "${OUT_DIR}/Porch_clean_q20_sorted_dedup_abra2.flagstat.txt"
samtools stats -@ "${THREADS}" "${FINAL_BAM}" > "${OUT_DIR}/Porch_clean_q20_sorted_dedup_abra2.samtools_stats.txt"
samtools idxstats -@ "${THREADS}" "${FINAL_BAM}" > "${OUT_DIR}/Porch_clean_q20_sorted_dedup_abra2.idxstats.tsv"

cat > "${OUT_DIR}/Porch_alignment_manifest.tsv" <<EOF
sample_id	bam_path	bai_path	ref	r1	r2
Porch	${FINAL_BAM}	${FINAL_BAM}.bai	${REF}	${R1}	${R2}
EOF

echo "Wrote ${FINAL_BAM}"
