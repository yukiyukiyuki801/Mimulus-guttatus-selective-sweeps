"""CLUES2 selection coefficients restricted to the CURRENT sweep windows (no new fits).
Inputs: existing CLUES2 fits for North (clues2_north_isafe_recent_selection_20261108), Coast and South
(clues2_{coast,south}_isafe_recent_20261111): one iSAFE marker per 50-kb own-group target that was argmax hard/soft; constant vs
two-epoch (0-20,000 / 20,000-50,000 generations) native fits. Every current window (keep_primary, P(H)+P(S) >= 0.9) has argmax hard or
soft, so the current set is a subset of the fitted targets. Windows are retyped by the 3-fold rule. Reported per group and type:
current windows, windows with a fitted (segregating, estimable) marker, median s_recent and s_older (two-epoch fit, used for group
comparisons as in the original reports), fraction with recent 95% CI above 0, and fraction preferring two epochs (delta AIC > 2).
Group contrasts (der - anc median s_recent) with 1,000 bootstraps over 1-Mb blocks (seed 20261205)."""
import numpy as np, pandas as pd
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; O = f'{SS}/q2_clues2_current_windows_20261205'
RT = {'north': f'{SS}/clues2_north_isafe_recent_selection_20261108', 'coast': f'{SS}/clues2_coast_isafe_recent_20261111', 'south': f'{SS}/clues2_south_isafe_recent_20261111'}
TJ = {'north': f'{SS}/clues2_north_isafe_recent_trajectories_20261108', 'coast': RT['coast'], 'south': RT['south']}
H = pd.read_csv(f'{SS}/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv', sep='\t')
H = H[(H.keep_primary.astype(str) == 'True') & (H.central_sweep_score >= .9)].copy()
H['type3'] = np.where(H.prob_hard >= 3 * H.prob_soft, 'hard', np.where(H.prob_soft >= 3 * H.prob_hard, 'soft', 'ambiguous'))
out = []; trj = []
for pair, root in RT.items():
    a = pd.read_csv(f'{root}/results/selected_marker_audit.tsv', sep='\t', usecols=['task_id', 'target', 'group', 'chrom', 'start0', 'position1'])
    c = pd.read_csv(f'{root}/results/selection_coefficients.tsv', sep='\t')
    two = c[c.model == 'two_epoch'].set_index(['task_id', 'target']); one = c[c.model == 'constant'].set_index(['task_id', 'target'])
    m = a.drop_duplicates(['task_id', 'target']).merge(H[['group', 'chrom', 'start0', 'type3', 'central_sweep_score']], on=['group', 'chrom', 'start0'], how='inner')
    for r in m.itertuples():
        k = (r.task_id, r.target); t = two.loc[k] if k in two.index else None; o = one.loc[k] if k in one.index else None
        ok = t is not None and t.state == 'complete'
        out.append(dict(pair=pair, target=r.target, group=r.group, chrom=r.chrom, start0=r.start0, type=r.type3, score=r.central_sweep_score, position1=r.position1,
                        case_id=t.case_id if ok else np.nan, estimable=ok, s_recent=t.s_recent if ok else np.nan, s_older=t.s_older if ok else np.nan,
                        recent_lower95=t.recent_lower95 if ok else np.nan, recent_upper95=t.recent_upper95 if ok else np.nan,
                        delta_AIC_constant_minus_two=(o.AIC_relative_to_neutral - t.AIC_relative_to_neutral) if ok else np.nan))
    # windows of the current set with no fitted marker (no eligible iSAFE candidate, fixed, etc.)
    ws = pd.read_csv(f'{root}/results/window_candidate_status.tsv', sep='\t', usecols=['group', 'chrom', 'start0', 'status', 'reason'])
    cur = H[H.group.isin(ws.group.unique())].merge(ws, on=['group', 'chrom', 'start0'], how='left')
    have = set(zip(m.group, m.chrom, m.start0))
    for r in cur.drop_duplicates(['group', 'chrom', 'start0']).itertuples():
        if (r.group, r.chrom, r.start0) not in have:
            out.append(dict(pair=pair, target='anc' if '_anc_' in r.group else 'der', group=r.group, chrom=r.chrom, start0=r.start0, type=r.type3, score=r.central_sweep_score,
                            estimable=False, no_marker_reason=f'{r.status}: {r.reason}' if isinstance(r.status, str) else 'not in CLUES2 target set'))
D = pd.DataFrame(out); D['block'] = D.chrom + ':' + (D.start0 // 1_000_000).astype(str)
D.to_csv(f'{O}/results/CLUES2_current_windows_markers.tsv', sep='\t', index=False)
rows = []
for (pair, tgt, ty), d in pd.concat([D, D.assign(type='all')]).groupby(['pair', 'target', 'type']):
    e = d[d.estimable]
    rows.append(dict(pair=pair, target=tgt, type=ty, current_windows=len(d), fitted=len(e), median_s_recent=e.s_recent.median(), median_s_older=e.s_older.median(),
                     frac_recent_CI_above0=(e.recent_lower95 > 0).mean() if len(e) else np.nan, frac_two_epoch_preferred=(e.delta_AIC_constant_minus_two > 2).mean() if len(e) else np.nan))
S = pd.DataFrame(rows)
rng = np.random.default_rng(20261205); cs = []
for pair, d in D[D.estimable].groupby('pair'):
    a, b = d[d.target == 'anc'], d[d.target == 'der']; bl = d.block.unique(); v = []
    for _ in range(1000):
        x = pd.concat([d[d.block == k] for k in rng.choice(bl, len(bl))]); A, Bb = x[x.target == 'anc'], x[x.target == 'der']
        if len(A) >= 3 and len(Bb) >= 3: v.append(Bb.s_recent.median() - A.s_recent.median())
    cs.append(dict(pair=pair, n_anc=len(a), n_der=len(b), der_minus_anc_median_s_recent=b.s_recent.median() - a.s_recent.median(), lo95=np.quantile(v, .025), hi95=np.quantile(v, .975)))
C = pd.DataFrame(cs)
S.to_csv(f'{O}/results/CLUES2_current_windows_summary.tsv', sep='\t', index=False); C.to_csv(f'{O}/results/CLUES2_current_windows_der_vs_anc.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print(S[S.type == 'all'].round(5).to_string(index=False)); print(S[S.type != 'all'].round(5).to_string(index=False)); print(C.round(5).to_string(index=False))
