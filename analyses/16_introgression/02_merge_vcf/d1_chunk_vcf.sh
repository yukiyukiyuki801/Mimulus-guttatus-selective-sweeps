#!/usr/bin/env bash
# Dsuite input: per-1-Mb merged VCF of exactly the passing informative sites from s4
# (same SNPable mask, DP<3 -> missing, site filters, taxon call rates, Porch homozygous), Hutchinson + lab samples.
set -euo pipefail
module load BCFtools/1.21-GCC-12.2.0
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113
C=$1; REG=$2; T=${TMPDIR:-$R/work/tmp}/$C.d; mkdir -p $T
OUT=$R/dsuite/vcf_chunks/$C.vcf.gz
PY=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python
CHR=${REG%%:*}
$PY -c "import numpy as np,sys; z=np.load('$R/work/chunks/$C.npz'); np.savetxt(sys.stdout, np.c_[np.repeat('$CHR',len(z['pos'])), z['pos']], fmt='%s', delimiter='\t')" > $T/sites.tsv
if [[ ! -s $T/sites.tsv ]]; then echo "$C no_sites"; touch $R/dsuite/vcf_chunks/$C.empty; rm -rf $T; exit 0; fi
for D in hutchinson lab; do
  case $D in hutchinson) V=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/smcpp_runs/smcpp_final/vcf/hutchinson_unfiltered.vcf.gz;; lab) V=/home/mf2235/ycga_work/vcfs/allIndv_PlusPorch_rename.allSites.vcf.gz;; esac
  bcftools view -r "$REG" -T $T/sites.tsv -S $R/design/$D.samples.txt -Ou "$V" |
    bcftools filter -S . -e 'FMT/DP<3' -Ou | bcftools view -a -Ou | bcftools view -i 'TYPE="ref" || TYPE="snp"' -M2 -Ou |
    bcftools annotate -x INFO,^FMT/GT -Oz -o $T/$D.vcf.gz
  bcftools index -f $T/$D.vcf.gz
done
bcftools merge -m snps $T/hutchinson.vcf.gz $T/lab.vcf.gz -Ou | bcftools view -m2 -M2 -v snps -Oz -o $OUT
bcftools index -f $OUT
echo "$C sites_list $(wc -l < $T/sites.tsv) merged_biallelic $(bcftools index -n $OUT)"
rm -rf $T
