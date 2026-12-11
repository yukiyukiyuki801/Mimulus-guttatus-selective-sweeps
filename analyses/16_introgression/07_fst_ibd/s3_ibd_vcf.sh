#!/bin/bash
#SBATCH --job-name=ibdfst_vcf
#SBATCH --partition=day,ycga
#SBATCH --account=coughlan
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=6:00:00
#SBATCH --array=1-14
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ibd_fst_species_20261204/logs/ibdvcf_%a.out
# IBD input: 856 samples (no Porch, no duplicate lab controls),
# biallelic SNPs from the species-analysis merged VCF (already SNPable k80, DP>=3, QUAL/depth filtered),
# per-site missingness <=10% among the 856, minor allele count >=2.
set -euo pipefail
module load BCFtools/1.21-GCC-13.3.0
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ibd_fst_species_20261204
SP=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113
c=$(printf "Chr_%02d" $SLURM_ARRAY_TASK_ID)
mkdir -p $R/work/ibdvcf
bcftools view -S $R/design/ibd_samples_856.txt $SP/dsuite/vcf/$c.vcf.gz -Ou \
 | bcftools +fill-tags -Ou -- -t F_MISSING,AC,AN \
 | bcftools view -m2 -M2 -v snps -i 'F_MISSING<=0.1 && AC>=2 && AC<=AN-2' -Ou \
 | bcftools annotate -x INFO,QUAL -Oz -o $R/work/ibdvcf/$c.vcf.gz
bcftools index -f $R/work/ibdvcf/$c.vcf.gz
echo $c $(bcftools index -n $R/work/ibdvcf/$c.vcf.gz)
