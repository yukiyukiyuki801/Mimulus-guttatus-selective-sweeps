"""per-sample observed heterozygosity = heterozygous / called genotypes at biallelic SNPs,
Chr_01 positions 1-10,000,000, from the filtered variant VCF hutchinson_variable.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf.gz
(same definition as the 25 Nov slide). Input: stdin from `bcftools query -i 'TYPE="snp" && N_ALT=1' -f '%CHROM\t%POS[\t%GT]\n'`.
Output: results/sample_heterozygosity_chr01_10Mb.tsv"""
import sys, numpy as np, pandas as pd
names = open(sys.argv[1]).read().split(); n = len(names); het = np.zeros(n); called = np.zeros(n); sites = 0
for line in sys.stdin:
    f = line.rstrip('\n').split('\t')
    if f[0] != 'Chr_01' or int(f[1]) > 10_000_000: break
    g = np.array(f[2:])
    c = ~np.isin(g, ['./.', '.|.', '.']); h = np.isin(g, ['0/1', '1/0', '0|1', '1|0'])
    called += c; het += h; sites += 1
pd.DataFrame(dict(sample=names, called=called.astype(int), het=het.astype(int), heterozygosity=het / np.maximum(called, 1), sites=sites)).to_csv(sys.argv[2], sep='\t', index=False)
print('sites', sites)
