#!/bin/bash
#SBATCH -p day,ycga -c 2 --mem=8G -t 6:00:00 -J het662 -o /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/sample_crosstype_audit_20261203/logs_het_%j.out
module load BCFtools/1.21-GCC-13.3.0
V=$(readlink -f /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/hutchinson_variable.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf.gz)
bcftools query -l $V > /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/sample_crosstype_audit_20261203/results/vcf_samples.txt
bcftools query -i 'TYPE="snp" && N_ALT=1' -f '%CHROM\t%POS[\t%GT]\n' $V | /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/diploshic_env/bin/python /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/sample_crosstype_audit_20261203/software/heterozygosity.py /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/sample_crosstype_audit_20261203/results/vcf_samples.txt /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/sample_crosstype_audit_20261203/results/sample_heterozygosity_chr01_10Mb.tsv
