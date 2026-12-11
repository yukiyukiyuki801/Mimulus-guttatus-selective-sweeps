#!/bin/bash
#SBATCH --job-name=realign1
#SBATCH --ntasks=1
#SBATCH --time=7-00:00:00
#SBATCH --mem=150g
#SBATCH --cpus-per-task=30
#SBATCH --partition=week
#SBATCH -o realign1.out
#SBATCH -e realign1.err

conda activate Java/11.0.16
module load SAMtools

ref=/gpfs/gibbs/project/coughlan/shared/genomes/ref/Mimulus_guttatus_var_IM62_v3.mainGenome.fasta
out=/gpfs/ycga/project/coughlan/shared/hutchinson2025/realigned

cd /gpfs/ycga/project/coughlan/shared/hutchinson2025/dedup

for sp in $(cat list_dedupbam_batch1.txt) # Batches of 170 samples
do
echo "Processing sample ${sp}"
samtools index ${sp} -@ 30
abra2 \
--in ${sp} \
--out $out/$(echo "${sp}" | awk -F '.' '{print $1}')_abra2.bam \
--ref $ref \
--threads 30 \
--tmpdir tmp_abra2
done

