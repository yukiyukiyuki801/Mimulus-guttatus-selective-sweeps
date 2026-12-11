#!/bin/bash
#SBATCH --job-name=ndec_merge_8
#SBATCH --cpus-per-task=50
#SBATCH --time=24:00:00
#SBATCH --mem=200G
#SBATCH --output=ndec_merge_8.%j.out
#SBATCH --error=ndec_merge_8.%j.err

set -euo pipefail

module load BCFtools

threads="${SLURM_CPUS_PER_TASK:-50}"
sample_count=8

source_vcf="/home/mf2235/ycga_work/vcfs/allIndv_PlusPorch_rename.allSites.vcf.gz"
site_vcf="/vast/palmer/scratch/coughlan/ps2327/overlap_samples_sites.max20missing.vcf.gz"
keep_samples="/vast/palmer/scratch/coughlan/ps2327/northern_decorus_8samples.keep.txt"

subset_vcf="/vast/palmer/scratch/coughlan/ps2327/northern_decorus_${sample_count}samples.overlap_sites.vcf.gz"
merged_vcf="/vast/palmer/scratch/coughlan/ps2327/merged_overlap_plus_northern_decorus_${sample_count}samples.vcf.gz"

if [[ ! -f "${source_vcf}.tbi" && ! -f "${source_vcf}.csi" ]]; then
    bcftools index --threads "${threads}" -f "${source_vcf}"
fi

if [[ ! -f "${site_vcf}.tbi" && ! -f "${site_vcf}.csi" ]]; then
    bcftools index --threads "${threads}" -f "${site_vcf}"
fi

bcftools view \
    --threads "${threads}" \
    -S "${keep_samples}" \
    -R "${site_vcf}" \
    -Oz \
    -o "${subset_vcf}" \
    "${source_vcf}"

bcftools index --threads "${threads}" -f "${subset_vcf}"

bcftools merge \
    --threads "${threads}" \
    -Oz \
    -o "${merged_vcf}" \
    "${subset_vcf}" \
    "${site_vcf}"

bcftools index --threads "${threads}" -f "${merged_vcf}"

echo "Created:"
echo "  ${subset_vcf}"
echo "  ${merged_vcf}"
