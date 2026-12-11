#!/usr/bin/env python3
"""task 4: per-population hard-share gradient re-tabulated under current rules.
Reuses the per-window predictions of this pop55 rerun (work/pred_Chr_*.tsv.gz; frozen
CNNs, n8/n6 units and 5 random same-clade controls). No classifier is rerun. Same summary as that analysis' s4_summarize.py
(hard share per set, mean over a unit's subsets / controls, unit-minus-control, km from the clade core = mean coordinate of the clade's
ancestral focal group, Spearman across populations), with window rules:
  old_argmax_nofilter  : original five-class call (parity check against distance_correlations.tsv);
  P0.9_3fold_filter    : P(hard)+P(soft) >= 0.9, 3-fold typing, SNP filter;
  P0.7_3fold_filter    : same at 0.7.
SNP filter for population units: the 50-kb target must pass H6 keep_primary (>=200 within-group SNPs, >=30% callable) in BOTH focal
groups of the unit's clade (per-population SNP counts were not saved; this removes the clade's SNP-poor regions)."""
import glob, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
R = f'{SS}/population_sweeps_pop55_20261208'
OUT = f'{R}/results'
use = ['set_id', 'design', 'kind', 'unit', 'clade3', 'lineage', 'classifier', 'chrom', 'target_start0', 'call', 'p_hard', 'p_soft']
P = pd.concat(pd.read_csv(f, sep='\t', usecols=use, dtype={'unit': str}) for f in sorted(glob.glob(f'{R}/work/pred_Chr_*.tsv.gz')))
T = pd.read_csv(f'{SS}/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv', sep='\t')
T['keep'] = T.keep_primary.astype(str) == 'True'
CG = {'northern': ['north_anc_node672', 'north_der_node968'], 'southern': ['south_anc_node1145_noSCH', 'south_der_node1194'], 'coastal': ['coast_anc_node997', 'coast_der_node1057']}
K = []
for c, gs in CG.items():
    k = T[T.group.isin(gs)].groupby(['chrom', 'start0']).keep.agg(lambda x: bool(x.all()) and len(x) == 2).reset_index()
    K.append(k.assign(clade3=c))
K = pd.concat(K).rename(columns={'start0': 'target_start0', 'keep': 'keep_clade'})
P = P.merge(K, on=['clade3', 'chrom', 'target_start0'], how='left'); P['keep_clade'] = P.keep_clade.fillna(False).astype(bool)
sup = P.p_hard + P.p_soft
t3 = np.where(P.p_hard >= 3 * P.p_soft, 'hard', np.where(P.p_soft >= 3 * P.p_hard, 'soft', 'ambiguous'))
meta = pd.read_csv(f'{R}/design/sample_metadata_662.tsv', sep='\t')
pm = pd.read_csv(f'{SS}/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv', sep='\t', header=None, names=['BAM', 'g'])
anc = {'northern': 'north_anc_node672', 'coastal': 'coast_anc_node997', 'southern': 'south_anc_node1145_noSCH'}
def hav(a, b, c, d):
    r = np.pi / 180; q = np.sin((c - a) * r / 2) ** 2 + np.cos(a * r) * np.cos(c * r) * np.sin((d - b) * r / 2) ** 2; return 12742 * np.arcsin(np.sqrt(q))
core = {c: meta[meta.BAM.isin(pm[pm.g == g].BAM)][['Lat', 'Long']].mean() for c, g in anc.items()}
loc = pd.read_csv(f'{R}/design/units_pop55.tsv', sep='\t').set_index('unit')[['latitude', 'longitude']].rename(columns={'latitude': 'Lat', 'longitude': 'Long'})
keys = ['set_id', 'design', 'kind', 'unit', 'clade3', 'lineage', 'classifier']
allU, allC = [], []
for rule in ('old_argmax_nofilter', 'P0.9_3fold_filter', 'P0.7_3fold_filter'):
    if rule == 'old_argmax_nofilter':
        Q = P[keys].assign(t=P['call'].values, sel=True)
    else:
        cut = .9 if '0.9' in rule else .7
        Q = P[keys].assign(t=t3, sel=(sup >= cut) & P.keep_clade)
        Q = Q[P.keep_clade.values]  # denominators: filtered targets only
    Q = Q.assign(h=(Q.t == 'hard') & Q.sel, s=(Q.t == 'soft') & Q.sel, a=(Q.t == 'ambiguous') & Q.sel)
    f = Q.groupby(keys).agg(n_windows=('h', 'size'), n_hard=('h', 'sum'), n_soft=('s', 'sum'), n_amb=('a', 'sum')).reset_index()
    f['hard'] = f.n_hard / f.n_windows; f['soft'] = f.n_soft / f.n_windows
    f['hard_share'] = f.n_hard / (f.n_hard + f.n_soft)
    f['classifier_role'] = np.where(f.classifier.str.contains('_anc_'), 'anc_classifier', 'der_classifier')
    cols = ['n_windows', 'n_hard', 'n_soft', 'n_amb', 'hard', 'soft', 'hard_share']
    u = f.groupby(['design', 'kind', 'unit', 'clade3', 'lineage', 'classifier_role'])[cols].mean().reset_index()
    U = u[u.kind == 'unit'].merge(u[u.kind == 'control'], on=['design', 'unit', 'clade3', 'lineage', 'classifier_role'], suffixes=('', '_ctrl'))
    for c in ('hard', 'soft', 'hard_share'): U[f'{c}_minus_ctrl'] = U[c] - U[f'{c}_ctrl']
    U['km_from_core'] = [hav(core[c].Lat, core[c].Long, loc.Lat[x], loc.Long[x]) for c, x in zip(U.clade3, U.unit)]
    U.insert(0, 'rule', rule); allU.append(U.drop(columns=['kind', 'kind_ctrl']))
    for (d, c, r), g in U.groupby(['design', 'clade3', 'classifier_role']):
        for y in ['hard_share', 'hard_share_minus_ctrl', 'soft', 'hard']:
            ok = g[y].notna()
            rho, p = spearmanr(g.km_from_core[ok], g[y][ok]) if ok.sum() >= 4 else (np.nan, np.nan)
            allC.append(dict(rule=rule, design=d, clade3=c, classifier_role=r, metric=y, n_units=int(ok.sum()),
                             median_sweeps_per_unit=float((g.n_hard + g.n_soft).median()), spearman_rho=rho, p=p))
U = pd.concat(allU); C = pd.DataFrame(allC)
U.to_csv(f'{OUT}/population_unit_vs_control_current_rules.tsv', sep='\t', index=False)
C.to_csv(f'{OUT}/population_distance_correlations_current_rules.tsv', sep='\t', index=False)
old = pd.read_csv(f'{R}/results/distance_correlations.tsv', sep='\t')
chk = C[C.rule == 'old_argmax_nofilter'].merge(old, on=['design', 'clade3', 'classifier_role', 'metric'], suffixes=('', '_old'))
par = float(np.nanmax(np.abs(chk.spearman_rho - chk.spearman_rho_old)))
json.dump(dict(status='complete', analysis='', parity_max_abs_rho_diff_vs_original=par), open(f'{OUT}/t4_completion.json', 'w'), indent=1)
pd.set_option('display.width', 250); print('parity', par)
print(C[(C.clade3 != 'coastal') & C.metric.isin(['hard_share', 'hard_share_minus_ctrl', 'soft'])].round(3).to_string(index=False))
