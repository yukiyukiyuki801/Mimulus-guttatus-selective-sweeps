#!/bin/bash
#SBATCH --job-name=selfsens_roh
#SBATCH --account=coughlan
#SBATCH --partition=day,ycga,week
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --array=0-2
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/selfing_sensitivity_diversity_roh_20261204/logs/roh_%A_%a.out
# Same inputs/filters/PLINK settings as scripts/542_run_roh_six_focal_snpable_maf05_missing20.sbatch,
# except samples are subset FIRST so F_MISSING and MAF are recomputed within the subset (all six groups pooled, as in the original).
# FULL is rerun as a reproduction control of the existing call set.
set -euo pipefail
module purge; module load BCFtools/1.21-GCC-13.3.0 PLINK/1.9b_6.21-x86_64
SETS=(FULL NO_G2PLUS OUTCROSSED_ONLY); S=${SETS[$SLURM_ARRAY_TASK_ID]}
O=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/selfing_sensitivity_diversity_roh_20261204/roh_rerun/$S; mkdir -p $O; cd $O
IN=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ld_decay_six_focal_poplddecay_snpable_filtered/vcf/by_chr
ls $IN/six_focal.Chr_{01..14}.variant_only.no_maf.snpable_filtered.vcf.gz > vcfs.txt
if [[ ! -s $S.vcf.gz.csi ]]; then
bcftools concat --threads 4 -f vcfs.txt -Ou | bcftools view --threads 4 -S /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/selfing_sensitivity_diversity_roh_20261204/roh_rerun/$S.samples --force-samples -Ou |
  bcftools +fill-tags --threads 4 -Ou -- -t F_MISSING,MAF | bcftools view --threads 4 -i 'INFO/F_MISSING<0.2 && INFO/MAF>=0.05' -Oz -o $S.vcf.gz
bcftools index -f $S.vcf.gz
fi
bcftools index -n $S.vcf.gz > n_sites.txt
plink --vcf $S.vcf.gz --make-bed --double-id --allow-extra-chr --set-missing-var-ids @:# --out $S --threads 4
for k in 100 300 500; do
plink --bfile $S --allow-extra-chr --homozyg --homozyg-kb $k --homozyg-snp 50 --homozyg-density 50 --homozyg-gap 1000 --homozyg-window-snp 50 --homozyg-window-het 1 --homozyg-window-missing 5 --homozyg-window-threshold 0.05 --out $S.min${k}kb --threads 4
done
rm -f $S.bed  # keep VCF, bim/fam, ROH outputs
