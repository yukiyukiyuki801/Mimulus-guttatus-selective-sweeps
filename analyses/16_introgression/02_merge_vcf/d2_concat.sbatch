#!/usr/bin/env bash
#SBATCH --job-name=spintro_dcat
#SBATCH --partition=priority
#SBATCH --account=prio_coughlan
#SBATCH --qos=prio_coughlan
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --array=1-14
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113/dsuite/logs/cat_%A_%a.out
set -euo pipefail
module load BCFtools/1.21-GCC-12.2.0
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113
CHR=$(printf 'Chr_%02d' $SLURM_ARRAY_TASK_ID)
ls $R/dsuite/vcf_chunks/${CHR}_*.vcf.gz | sort > $R/dsuite/vcf/$CHR.list
bcftools concat -f $R/dsuite/vcf/$CHR.list -Oz -o $R/dsuite/vcf/$CHR.vcf.gz
bcftools index -f $R/dsuite/vcf/$CHR.vcf.gz
echo $CHR $(bcftools index -n $R/dsuite/vcf/$CHR.vcf.gz)
