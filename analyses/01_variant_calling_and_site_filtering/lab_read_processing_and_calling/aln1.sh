#!/bin/bash
#SBATCH --job-name=aln1
#SBATCH --ntasks=1
#SBATCH --time=6-00:00:00
#SBATCH --mem=150g
#SBATCH --cpus-per-task=30
#SBATCH --partition=week
#SBATCH -o aln1.out
#SBATCH -e aln1.err

module load BWA
module load SAMtools

clean=/home/ha449/palmer_scratch/hutchinson/clean/
out=/home/ha449/palmer_scratch/hutchinson/sorted/

for sp in $(cat /home/ha449/palmer_scratch/hutchinson/list_roots_batch1-2-3.txt)
do
echo "Processing sample ${sp}"
bwa mem -M -t 30 /gpfs/gibbs/project/coughlan/shared/genomes/ref/Mimulus_guttatus_var_IM62_v3.mainGenome.fasta \
$clean$(echo "${sp}" | awk -F '/' '{print $2}')R1_001_clean.fastq.gz \
$clean$(echo "${sp}" | awk -F '/' '{print $2}')R2_001_clean.fastq.gz | \
samtools view -q 20 -@30 -b | \
samtools sort -@30 -o $out$(echo "${sp}" | awk -F '/' '{print $2}')clean_q20_sorted.bam
done
