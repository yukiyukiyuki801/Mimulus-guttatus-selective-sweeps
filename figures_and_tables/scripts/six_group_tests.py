"""ancestral vs derived tests for the six-group figure (plan Fig 2).
pi and Tajima's D: windows (25-kb, primary pass) averaged within 1-Mb blocks; blocks present in both groups of a pair compared with a
Wilcoxon signed-rank test (blocks reduce window autocorrelation). Heterozygosity per called site, total ROH (Mb) and load ratios
(deleterious, LoF; SNPable-masked est-sfs weighted): per individual, Mann-Whitney U (two-sided), for all plants and, where cross types
are known, without selfed G2+ lines. Output results/six_group_anc_der_tests.tsv."""
import numpy as np, pandas as pd
from scipy.stats import wilcoxon, mannwhitneyu
F = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4'; S = f'{F}/selection_scans'; O = f'{F}/paper_figures_plosbio_20261204'
P = {'North': ('north_anc_node672', 'north_der_node968'), 'South': ('south_anc_node1145_noSCH', 'south_der_node1194'), 'Coast': ('coast_anc_node997', 'coast_der_node1057')}
rows = []
w = pd.read_csv(f'{S}/window_stats_25kb_callable30_20261108/results/group_stats_25kb.tsv.gz', sep='\t', usecols=['chrom', 'start0', 'group', 'pi', 'tajimas_d', 'pass_primary'])
w = w[w.pass_primary.astype(str) == 'True']; w['block'] = w.chrom + ':' + (w.start0 // 1_000_000).astype(str)
for stat in ['pi', 'tajimas_d']:
    b = w.groupby(['group', 'block'])[stat].mean().unstack(0)
    for c, (a, d) in P.items():
        x = b[[a, d]].dropna(); r = wilcoxon(x[d], x[a])
        rows.append(dict(statistic=stat, clade=c, set='all', unit='1-Mb blocks (paired)', n_anc=len(x), n_der=len(x), median_anc=x[a].median(), median_der=x[d].median(), p=r.pvalue))
ind = pd.read_csv(f'{S}/selfing_sensitivity_diversity_roh_20261204/results/roh_het_per_individual.tsv', sep='\t')
ind = ind[ind.callset == 'existing_MAF_on_131']
lo = pd.read_csv(f'{F}/genetic_load_six_focal/sift4g_all_refalt_uniref100/load_estsfs_weighted/tables/six_focal.snpable_masked.sift4g_refalt_estsfs_weighted.per_individual_load_ratios.tsv', sep='\t')
ct = pd.read_csv(f'{S}/sample_crosstype_audit_20261203/results/six_group_sample_crosstype.tsv', sep='\t').set_index('BAM').cross_type
G2 = {'G2', 'G3', 'G4', 'G5', 'G6', 'G7', 'Inbred', 'Selfed G2+ (old lab line)'}
tabs = {'heterozygosity': ind.rename(columns={'BAM': 'sample', 'het_per_called_site': 'v'}), 'ROH_total_Mb': ind.rename(columns={'BAM': 'sample', 'total_roh_mb': 'v'})}
for cat in ['deleterious', 'lof']: tabs[f'load_{cat}'] = lo[lo.category == cat].rename(columns={'ratio_to_synonymous': 'v'})
for stat, t in tabs.items():
    t = t.copy(); t['g2'] = t['sample'].map(ct).isin(G2)
    for sset, tt in [('all', t), ('without_G2plus', t[~t.g2])]:
        for c, (a, d) in P.items():
            xa, xd = tt[tt.group == a].v.dropna(), tt[tt.group == d].v.dropna()
            if len(xa) < 3 or len(xd) < 3: continue
            rows.append(dict(statistic=stat, clade=c, set=sset, unit='individuals', n_anc=len(xa), n_der=len(xd), median_anc=xa.median(), median_der=xd.median(), p=mannwhitneyu(xa, xd).pvalue))
R = pd.DataFrame(rows); R['sig'] = np.where(R.p < .001, '***', np.where(R.p < .01, '**', np.where(R.p < .05, '*', 'n.s.')))
R.to_csv(f'{O}/results/six_group_anc_der_tests.tsv', sep='\t', index=False); pd.set_option('display.width', 200); print(R.round(5).to_string(index=False))
