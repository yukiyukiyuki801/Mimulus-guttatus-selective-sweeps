#!/usr/bin/env python3
"""task 3: B4 surfing vs selection restricted to current-rule sweep windows.
Reuses the per-marker B4 results of hardsoft_colonization_hypotheses_20261112 (b2_b4_gradient_surfing.py: derived-allele
frequency vs km from clade core across all 662-guttatus populations, Spearman rho; null = up to 200 frequency-matched (+-0.05) random
SNPs of the same chromosome; B4_abs_pct = percentile of |rho| in the null |rho|). Each marker's value does not depend on which windows
are selected, so the per-marker numbers are reused without recomputation. Markers (highest-Hudson-FST Relate-dated marker per window)
are mapped to their 50-kb target via task_id -> chrom/start0 (same recipe as relate_three_pair_FSC_comparison_20261111/software/
current_rules_funnel.py), then joined to H6 targets: keep_primary == True and P(hard)+P(soft) >= 0.9 (0.7 sensitivity), typed by the
3-fold rule. Summary as b2_b4_summary.py: fraction of markers with |rho| beyond the neutral 95th percentile (B4_abs_pct >= 0.95),
one-sided binomial test against 5%; Mann-Whitney soft vs hard on rho and on the beyond-null indicator via Fisher's exact test.
55-population version (8 Dec 2026): reads B2_B4_per_marker_pop55.tsv.gz (b2_b4_gradient_surfing_pop55.py: populations = the paper's
55 GEA populations, merged50km_cladeaware_max20_min4) and writes *_pop55 outputs; old new_pop outputs are kept."""
import numpy as np, pandas as pd
from scipy.stats import binomtest, fisher_exact
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
H = f'{SS}/hardsoft_colonization_hypotheses_20261112/results'
OUT = f'{SS}/current_rule_retabulation_20261207/results'
GRP = {('north', 'anc'): 'north_anc_node672', ('north', 'der'): 'north_der_node968', ('south', 'anc'): 'south_anc_node1145_noSCH',
       ('south', 'der'): 'south_der_node1194', ('coast', 'anc'): 'coast_anc_node997', ('coast', 'der'): 'coast_der_node1057'}
D = pd.read_csv(f'{SS}/relate_three_pair_FSC_comparison_20261111/results/dated_marker_classifications.tsv', sep='\t')
D = D[(D.marker_recipe == 'maximum_Hudson_FST_sensitivity') & D.window_class.isin(['hard', 'soft'])]
win = pd.concat([pd.read_csv(f'{SS}/relate_north_current_windows_20261107/results/candidate_mutation_ages.tsv', sep='\t', usecols=['task_id', 'target', 'chrom', 'start0']).assign(pair='north'),
                 pd.read_csv(f'{SS}/relate_coast_south_extension_20261110/coast/results/marker_observations.tsv', sep='\t', usecols=['task_id', 'target', 'chrom', 'start0']).assign(pair='coast'),
                 pd.read_csv(f'{SS}/relate_coast_south_extension_20261110/south/results/marker_observations.tsv', sep='\t', usecols=['task_id', 'target', 'chrom', 'start0']).assign(pair='south')]
                ).drop_duplicates(['pair', 'target', 'task_id']).rename(columns={'chrom': 'win_chrom'})
D = D.merge(win, on=['pair', 'target', 'task_id'], how='left'); assert D.start0.notna().all()
assert (D.win_chrom == D.chrom).all()
D = D[['pair', 'target', 'window_class', 'chrom', 'position1', 'start0']].drop_duplicates()
M = pd.read_csv(f'{H}/B2_B4_per_marker_pop55.tsv.gz', sep='\t')
M = M[M.status == 'ok']
# B2_B4 markers were deduplicated on (pair,target,chrom,position1); one marker can map to >1 window only if shared, keep all window links
X = M.merge(D, on=['pair', 'target', 'window_class', 'chrom', 'position1'], how='left')
n_unmapped = int(X.start0.isna().sum())
X['group'] = [GRP[(p, t)] for p, t in zip(X.pair, X.target)]
T = pd.read_csv(f'{H}/H6_targets_with_SNP_counts.tsv', sep='\t'); T['keep'] = T.keep_primary.astype(str) == 'True'
X = X.merge(T[['group', 'chrom', 'start0', 'prob_hard', 'prob_soft', 'keep']], on=['group', 'chrom', 'start0'], how='left')
X['support'] = X.prob_hard + X.prob_soft
X['type3'] = np.where(X.prob_hard >= 3 * X.prob_soft, 'hard', np.where(X.prob_soft >= 3 * X.prob_hard, 'soft', 'ambiguous'))
X.to_csv(f'{OUT}/B4_per_marker_with_current_rules_pop55.tsv.gz', sep='\t', index=False)
rows = []
def summ(d, **k):
    pc = d.B4_abs_pct.dropna(); n = len(pc); b = int((pc >= .95).sum())
    return dict(**k, n_markers=len(d), n_with_null=n, n_beyond_null95=b, frac_beyond_null95=b / n if n else np.nan,
                binom_p_vs_5pct=binomtest(b, n, .05, alternative='greater').pvalue if n else np.nan,
                median_rho=d.B4_rho.median(), frac_rho_positive=(d.B4_rho > 0).mean() if len(d) else np.nan)
for rule, cut, filt in (('old_argmax_nofilter', None, False), ('P0.9_3fold_filter', .9, True), ('P0.7_3fold_filter', .7, True)):
    for g, d0 in X.groupby('group', sort=False):
        d = d0 if cut is None else d0[(d0.support >= cut) & d0.keep]
        typcol = 'window_class' if cut is None else 'type3'
        rows.append(summ(d, rule=rule, group=g, type='all_sweep'))
        for t in ('hard', 'soft', 'ambiguous'):
            dd = d[d[typcol] == t]
            if cut is None and t == 'ambiguous': continue
            rows.append(summ(dd, rule=rule, group=g, type=t))
        h = d[d[typcol] == 'hard'].B4_abs_pct.dropna(); s = d[d[typcol] == 'soft'].B4_abs_pct.dropna()
        if len(h) and len(s):
            tab = [[int((s >= .95).sum()), int((s < .95).sum())], [int((h >= .95).sum()), int((h < .95).sum())]]
            rows.append(dict(rule=rule, group=g, type='soft_vs_hard_fisher_p', n_markers=len(h) + len(s), binom_p_vs_5pct=fisher_exact(tab).pvalue))
S = pd.DataFrame(rows); S.to_csv(f'{OUT}/B4_surfing_current_rules_pop55.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print('unmapped markers', n_unmapped); print(S.round(3).to_string(index=False))
