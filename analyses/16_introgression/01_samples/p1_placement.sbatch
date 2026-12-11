#!/usr/bin/env bash
#SBATCH --job-name=spintro_place
#SBATCH --partition=priority
#SBATCH --account=prio_coughlan
#SBATCH --qos=prio_coughlan
#SBATCH --cpus-per-task=14
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113/logs/placement_%j.out
# genotype the 35 untreed lab samples at the species-tree SNPs and merge with the tree samples.
set -euo pipefail
module load BCFtools/1.21-GCC-12.2.0
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113; W=$R/work/placement
T=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/nonguttatus_overlap_introgression_20261112/species_tree/work
MF=/home/mf2235/ycga_work/vcfs/allIndv_PlusPorch_rename.allSites.vcf.gz
for i in $(seq 1 14); do C=$(printf Chr_%02d $i)
 ( bcftools query -f '%CHROM\t%POS\n' $T/$C.merged.snps.vcf.gz > $W/$C.sites.tsv
   bcftools view -R $W/$C.sites.tsv -S $W/new_samples.txt -Ou $MF | bcftools filter -S . -e 'FMT/DP<3' -Oz -o $W/$C.new.vcf.gz && bcftools index -f $W/$C.new.vcf.gz
   bcftools merge -m both $T/$C.merged.snps.vcf.gz $W/$C.new.vcf.gz -Ou | bcftools view -T $W/$C.sites.tsv -m2 -M2 -v snps -Ou |
     bcftools query -H -f '%CHROM\t%POS[\t%GT]\n' | gzip -c > $W/$C.gt.tsv.gz ) &
done; wait; echo done
