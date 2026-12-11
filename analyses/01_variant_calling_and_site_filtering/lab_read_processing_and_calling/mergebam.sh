#!/bin/bash
#SBATCH --job-name=mergebam
#SBATCH --ntasks=1
#SBATCH --time=1-00:00:00
#SBATCH --mem=100g
#SBATCH -o mergebam.out
#SBATCH -e mergebam.err

module load picard/2.25.6-Java-11

out=/home/ha449/palmer_scratch/hutchinson/merged

cd /home/ha449/palmer_scratch/hutchinson/sorted/tmp

for sp in $(cat /home/ha449/palmer_scratch/hutchinson/sorted/tmp/list_bam45_duplicated.txt) # File names are separated by a double hyphen
do
echo "Processing sample ${sp}"
java -jar $EBROOTPICARD/picard.jar MergeSamFiles \
I=$(echo "${sp}" | awk -F '--' '{print $1}') \
I=$(echo "${sp}" | awk -F '--' '{print $2}') \
O=$out/$(echo "${sp}" | awk -F '_' '{print $1}')_clean_q20_sorted_merged.bam \
ASSUME_SORTED=true CREATE_INDEX=true
done
