#!/bin/bash
#SBATCH --job-name=dedup
#SBATCH --ntasks=1
#SBATCH --time=6-00:00:00
#SBATCH --mem=80g
#SBATCH --partition=week
#SBATCH -o dedup.out
#SBATCH -e dedup.err

module load picard/2.25.6-Java-11

out=/gpfs/ycga/project/coughlan/shared/hutchinson2025/dedup

# Get a list of bam files (one per sample)
cd /home/ha449/palmer_scratch/hutchinson/sorted/
ls *.bam > /home/ha449/palmer_scratch/hutchinson/list_bam_batch1-2-3.txt

for sp in $(cat /home/ha449/palmer_scratch/hutchinson/list_bam_batch1-2-3.txt)
do
echo "Processing sample ${sp}"
java -jar $EBROOTPICARD/picard.jar MarkDuplicates \
-I ${sp} \
-O $out/$(echo "${sp}" | awk -F '.' '{print $1}')_dedup.bam \
-M $out/$(echo "${sp}" | awk -F 'clean' '{print $1}')dedupmetrics.txt \
-REMOVE_DUPLICATES true
done
