#!/usr/bin/env python3
"""task 7: B7 introgression from non-guttatus species under the current window rules.
Reuses species_level_introgression_20261113/software/s14_B7_hardsoft_introgression.py exactly (same native-Dsuite-rule fixed
50-kb fdM tables, usable = n_usable >= 100, same common six-group eligible grid, same statistic = mean fdM in focal-class windows minus
other windows, same 10,000 within-chromosome circular shifts, same seed 20261114, same loop order). Only the window labels change:
recipient-group target is 'hard'/'soft' if keep_primary (H6), P(hard)+P(soft) >= 0.9 and typed by the 3-fold rule; every other
window is 'other' (as in the original, where 'other' was all non-focal windows). Part (1), genome-wide Dsuite D, does not use windows and
is unchanged. Part (3): clade-level donor -> guttatus candidate windows counted in current-rule hard/soft windows.
Parity: the old five-class labels are rerun first with a fresh rng(20261114) and must reproduce B7_window_fdM_by_sweep_class.tsv exactly.
Sensitivity: universe restricted to the recipient group's keep_primary targets (fresh rng(20261114))."""
import glob, numpy as np, pandas as pd
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113'
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
OUT = f'{SS}/current_rule_retabulation_20261207/results'
G = {'north_anc': 'north_anc_node672', 'north_der': 'north_der_node968', 'south_anc': 'south_anc_node1145_noSCH', 'south_der': 'south_der_node1194',
     'coast_anc': 'coast_anc_node997', 'coast_der': 'coast_der_node1057'}
F = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob(f'{R}/dsuite/fixed50kb/*_six.fixed50kb.tsv.gz'))])
F['f_dM'] = (F.ABBA - F.BABA) / F.fdM_den; F['usable'] = F.n_usable >= 100
st = pd.read_csv(f'{SS}/diploshic_sweep_overlap_20261110/results/all_coordinate_states.tsv', sep='\t')
st = st[st.common_six_group_eligible].sort_values(['chrom', 'start0']).reset_index(drop=True)
T = pd.read_csv(f'{SS}/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv', sep='\t')
T['keep'] = T.keep_primary.astype(str) == 'True'; T['support'] = T.prob_hard + T.prob_soft
T['cur'] = np.where(~T.keep | (T.support < .9), 'other', np.where(T.prob_hard >= 3 * T.prob_soft, 'hard', np.where(T.prob_soft >= 3 * T.prob_hard, 'soft', 'other')))
for g in G.values():
    t = T[T.group == g][['chrom', 'start0', 'cur', 'keep']].rename(columns={'cur': g + '_cur', 'keep': g + '_keep'})
    st = st.merge(t, on=['chrom', 'start0'], how='left'); assert st[g + '_cur'].notna().all(), g
def run(labcol, restrict_keep=False):
    rng = np.random.default_rng(20261114); rows = []
    for (P1, P2, P3), d in F[F.usable].groupby(['P1', 'P2', 'P3']):
        x = st.merge(d[['chrom', 'start0', 'f_dM']], on=['chrom', 'start0'], how='inner')
        if restrict_keep: x = x[x[G[P2] + '_keep'].astype(bool)]
        x = x.reset_index(drop=True)
        cls = x[G[P2] + labcol].values; f = x.f_dM.values; chroms = [np.where(x.chrom.values == c)[0] for c in x.chrom.unique()]
        for focal in ('soft', 'hard'):
            lab = cls == focal
            if lab.sum() == 0:
                for b in range(10000):
                    for ix in chroms: rng.integers(0, len(ix))
                rows.append(dict(P1=P1, recipient=P2, donor=P3, focal_class=focal, n_focal=0, n_windows=len(x))); continue
            obs = f[lab].mean() - f[~lab].mean(); null = np.empty(10000)
            for b in range(10000):
                pl = np.empty_like(lab)
                for ix in chroms: pl[ix] = np.roll(lab[ix], rng.integers(0, len(ix)))
                null[b] = f[pl].mean() - f[~pl].mean() if pl.any() else np.nan
            null = null[~np.isnan(null)]
            rows.append(dict(P1=P1, recipient=P2, donor=P3, focal_class=focal, n_focal=int(lab.sum()), n_windows=len(x), mean_fdM_focal=f[lab].mean(),
                             mean_fdM_other=f[~lab].mean(), diff=obs, p_greater=(1 + (null >= obs).sum()) / (len(null) + 1), p_less=(1 + (null <= obs).sum()) / (len(null) + 1),
                             top5pct_rate_focal=float(np.mean(f[lab] >= np.quantile(f, .95))), top5pct_rate_other=float(np.mean(f[~lab] >= np.quantile(f, .95)))))
    return pd.DataFrame(rows)
old = run('_class'); O = pd.read_csv(f'{R}/results/B7_window_fdM_by_sweep_class.tsv', sep='\t')
m = old.merge(O, on=['P1', 'recipient', 'donor', 'focal_class'], suffixes=('', '_o'))
assert len(m) == len(O) and all(np.allclose(m[c], m[c + '_o']) for c in ('n_focal', 'diff', 'p_greater', 'p_less')), 'old-label parity failed'
cur = run('_cur').assign(universe='all_common_windows'); sen = run('_cur', restrict_keep=True).assign(universe='recipient_keep_primary_only')
W = pd.concat([cur, sen]); W.to_csv(f'{OUT}/B7_window_fdM_current_rules.tsv', sep='\t', index=False)
C = pd.read_csv(f'{R}/results/selected_candidate_windows.tsv', sep='\t')
cl = {'gutN': 'north', 'gutS': 'south', 'gutC': 'coast'}; ov = []
for (P2, P3), d in C.groupby(['P2', 'P3']):
    c = cl[P2]; x = st.merge(d[['chrom', 'start0']].drop_duplicates(), on=['chrom', 'start0'], how='inner')
    for grp in ('anc', 'der'):
        col = G[f'{c}_{grp}'] + '_cur'
        for k in ('hard', 'soft'):
            ov.append(dict(recipient=P2, donor=P3, group=f'{c}_{grp}', cls=k, n_candidates=len(x), n_in_class=int((x[col] == k).sum()),
                           frac_candidates=float((x[col] == k).mean()) if len(x) else np.nan, frac_genome=float((st[col] == k).mean())))
pd.DataFrame(ov).to_csv(f'{OUT}/B7_candidate_windows_current_rules.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print('old-label parity OK'); print(W.round(4).to_string(index=False)); print(pd.DataFrame(ov).round(3).to_string(index=False))
