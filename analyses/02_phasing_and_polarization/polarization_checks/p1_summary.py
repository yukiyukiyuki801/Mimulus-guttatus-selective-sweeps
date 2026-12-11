#!/usr/bin/env python3
"""P1 summary: Porch vs tilingii ancestral-state consistency, per pair, by pooled guttatus derived-allele frequency (Porch
polarisation), and at the Q2 dated sweep markers. Agreement = agree / (agree + disagree) among sites where tilingii is
monomorphic for a REF/ALT allele in >=2 called individuals."""
import glob, numpy as np, pandas as pd
W = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112'
D = pd.concat([pd.read_csv(f, sep='\t', usecols=['pair', 'chrom', 'pos1', 'der_freq_pooled', 'category', 'porch_merged_check', 'tilingii_n_called'])
               for f in glob.glob(f'{W}/work/p1/*_Chr_*.tsv.gz')])
rows = []
def summ(x, **k):
    c = x.category.value_counts(); a, d = c.get('agree', 0), c.get('disagree', 0)
    rows.append(dict(**k, n_snps=len(x), agree=a, disagree=d, tilingii_polymorphic=c.get('tilingii_polymorphic', 0),
                     tilingii_missing=c.get('tilingii_missing', 0), tilingii_other_allele=c.get('tilingii_other_allele', 0),
                     agreement_among_resolved=a / (a + d) if a + d else np.nan, frac_resolved=(a + d) / len(x)))
for p, x in D.groupby('pair'):
    summ(x, pair=p, stratum='all')
    for lo, hi in [(0, .1), (.1, .5), (.5, .9), (.9, 1.01)]:
        summ(x[(x.der_freq_pooled >= lo) & (x.der_freq_pooled < hi)], pair=p, stratum=f'Porch-derived freq {lo}-{min(hi, 1)}')
# Q2 dated markers
Q = pd.read_csv(f'{W}/results/Q2_marker_origin.tsv', sep='\t', usecols=['pair', 'chrom', 'position1', 'marker_recipe', 'target', 'f_focal', 'f_partner', 'selection_window'])
M = Q.merge(D, left_on=['pair', 'chrom', 'position1'], right_on=['pair', 'chrom', 'pos1'], how='left')
M['category'] = M.category.fillna('not_in_pair_input')
for (p, rec), x in M[M.selection_window].groupby(['pair', 'marker_recipe']):
    summ(x, pair=p, stratum=f'Q2 selection-window markers: {rec}')
O = pd.DataFrame(rows); O.to_csv(f'{W}/results/P1_porch_vs_tilingii_polarization.tsv', sep='\t', index=False)
print('Porch merged-VCF check:', D.porch_merged_check.value_counts(dropna=True).to_dict())
pd.set_option('display.width', 250); print(O.round(3).to_string(index=False))
