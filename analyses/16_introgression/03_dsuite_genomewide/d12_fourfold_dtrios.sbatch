#!/usr/bin/env bash
#SBATCH --job-name=spintro_4f
#SBATCH --partition=day,ycga,scavenge
#SBATCH --requeue
#SBATCH --account=coughlan
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --array=1-16
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113/dsuite/logs/4f_%A_%a.out
# fourfold sensitivity: same Dsuite VCF sites restricted to annotated fourfold
# positions (degeneracy-all-sites.bed column 5 == 4, any transcript; BED 0-based -> VCF 1-based = column 3).
# Fix 18 Nov: chr13out uses a region-excluded fourfold site list (bcftools allows only one targets option).
# Tasks 1-14 = whole chromosomes; 15 = Chr_13 inversion (25318000-30003000); 16 = Chr_13 outside inversion.
set -euo pipefail
module load GCC/12.2.0 BCFtools/1.21-GCC-12.2.0
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113
DS=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/Dsuite_src/Build/Dsuite
O=$R/dsuite/out/fourfold_chr13_inversion_20261118; REG=Chr_13:25318000-30003000; i=$SLURM_ARRAY_TASK_ID
if (( i <= 14 )); then C=$(printf 'Chr_%02d' $i); T=$C; RO=""; else C=Chr_13; [[ $i == 15 ]] && { T=inv13; RO="-r $REG"; } || { T=chr13out; RO="-t ^$REG"; }; fi
S=$O/sites_$C.tsv
if [[ ! -s $S ]]; then awk -v c=$C '$1==c && $5==4 {print $1"\t"$3}' /gpfs/ycga/project/coughlan/shared/hutchinson2025/vcf/degeneracy-all-sites.bed | sort -u -k2,2n > $S.tmp.$i && mv $S.tmp.$i $S || true; fi
if [[ $T == chr13out ]]; then awk -F"\t" '!($2>=25318000 && $2<=30003000)' $S > $O/sites_chr13out.tsv; S=$O/sites_chr13out.tsv; RO=""; fi
bcftools view $RO -T $S -Oz -o $O/$T.vcf.gz $R/dsuite/vcf/$C.vcf.gz && bcftools index -f $O/$T.vcf.gz
bcftools index -n $O/$T.vcf.gz > $O/$T.nrecords.txt
cd $O; $DS Dtrios -k 20 -t $R/dsuite/sets/taxon_tree.nwk -o $O/ff_$T $O/$T.vcf.gz $R/dsuite/sets/main_SETS.txt
