#!/usr/bin/env bash
# Per-region per-taxon allele counts from one all-sites VCF.
# usage: s3_extract_counts.sh DATASET REGION OUT.tsv.gz
# Steps: keep this dataset's samples; genotype DP<3 -> missing; drop SNPable-k80 excluded bases; trim unobserved ALTs;
# keep invariant or biallelic SNP records; per-taxon/half AN and AC via +fill-tags -S.
set -euo pipefail
module load BCFtools/1.21-GCC-12.2.0
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113
D=$1; REG=$2; OUT=$3
case $D in
 hutchinson) V=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/smcpp_runs/smcpp_final/vcf/hutchinson_unfiltered.vcf.gz ;;
 lab) V=/home/mf2235/ycga_work/vcfs/allIndv_PlusPorch_rename.allSites.vcf.gz ;;
esac
MASK=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/smcpp_runs/smcpp_final/mask/Mimulus_guttatus_var_IM62_v3.snpable_k80.missing.sorted.merged.bed.gz
G=$(paste -sd' ' $R/design/$D.groups.txt)
F='%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP'; for g in $G; do F="$F\t%AN_$g\t%AC_$g"; done
{ printf 'pos\tref\talt\tqual\tinfo_dp'; for g in $G; do printf '\tAN_%s\tAC_%s' $g $g; done; printf '\n'
  bcftools view -r "$REG" -S $R/design/$D.samples.txt -T ^$MASK -Ou "$V" |
  bcftools reheader -s $R/design/$D.rename.tsv |
  bcftools filter -S . -e 'FMT/DP<3' -Ou |
  bcftools view -a -Ou |
  bcftools view -i 'TYPE="ref" || TYPE="snp"' -M2 -Ou |
  bcftools +fill-tags -Ou -- -S $R/design/$D.popfile.tsv -t AN,AC |
  bcftools query -f "$F\n" ; } | gzip -c > "$OUT"
