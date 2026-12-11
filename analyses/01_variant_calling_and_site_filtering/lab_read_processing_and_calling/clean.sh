#!/bin/bash
#SBATCH --job-name=clean
#SBATCH --ntasks=1
#SBATCH --time=20:00:00
#SBATCH --mem=20g
#SBATCH --partition=scavenge
#SBATCH --cpus-per-task=16
#SBATCH -o clean.out
#SBATCH -e clean.err

cd /gpfs/ycga/project/coughlan/shared/hutchinson2025/genomes
out=/home/ha449/palmer_scratch/hutchinson/clean/
for sp in $(cat ./list_roots_batch1-2-3.txt)
do
echo "fastp: Processing sample ${sp}"
/home/ha449/project/programs/fastp \
-i ${sp}R1_001.fastq.gz \
-I ${sp}R2_001.fastq.gz \
-o $out$(echo "${sp}" | awk -F '/' '{print $2}')R1_001_clean.fastq.gz \
-O $out$(echo "${sp}" | awk -F '/' '{print $2}')R2_001_clean.fastq.gz \
-j $out$(echo "${sp}" | awk -F '/' '{print $1}').json \
--detect_adapter_for_pe -g -x -c --thread 16
done
