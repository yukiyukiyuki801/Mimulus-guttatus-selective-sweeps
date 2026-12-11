"""confusion-corrected hard share (C1) under the CURRENT rules (supporting figure).
Calls on real windows (H6 keep_primary) and on held-out simulations fall into 4 categories: hard, soft, ambiguous (P(H)+P(S) >= 0.9,
3-fold rule) and not a sweep (< 0.9). Adjusted classify-and-count (ACC; Forman 2008): observed call distribution q = M^T p, with
M[i, j] = P(call j | true class i) from held-out simulations, solved for true-class proportions p >= 0, sum 1 (NNLS with a weighted
sum-to-one row, as in the original C1). Corrected hard share = p_hard / (p_hard + p_soft).
Confusion sources: (1) primary, each group's 1,500 discoal model-selection held-out histories (5 true classes, 300 each;
evaluation1500/heldout_predictions.tsv); (2) sensitivity, the 1,500 structured SLiM histories (3 true classes; 
diploshic_structured_neutral_20261121). Paired bootstrap (1,000): windows resampled in 1-Mb blocks with the same draw for both groups of
a pair (common kept windows), held-out histories resampled within true class. Seed 20261205."""
import json, numpy as np, pandas as pd
from scipy.optimize import nnls
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; O = f'{SS}/robustness_current_rules_20261205'
ACTIVE = json.load(open(f'{SS}/diploshic_active_group_results_20261110.json'))['groups']
PAIRS = {'north': ('north_anc_node672', 'north_der_node968'), 'south': ('south_anc_node1145_noSCH', 'south_der_node1194'), 'coast': ('coast_anc_node997', 'coast_der_node1057')}
CALLS = ['hard', 'soft', 'ambiguous', 'none']
def call(ph, ps):
    sw = ph + ps; return np.where(sw < .9, 'none', np.where(ph >= 3 * ps, 'hard', np.where(ps >= 3 * ph, 'soft', 'ambiguous')))
H = pd.read_csv(f'{SS}/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv', sep='\t')
H = H[H.keep_primary.astype(str) == 'True'].copy(); H['call'] = call(H.prob_hard.values, H.prob_soft.values)
H['block'] = H.chrom + ':' + (H.start0 // 1_000_000).astype(str)
src = {}
for g, info in ACTIVE.items():
    h = pd.read_csv(f"{info['root']}/results/evaluation1500/heldout_predictions.tsv", sep='\t'); h = h[h.role == 'model_selection']
    src[('discoal', g)] = pd.DataFrame(dict(truth=h.true_class.values, call=call(h.prob_hard.values, h.prob_soft.values)))
S = pd.read_csv(f'{SS}/diploshic_structured_neutral_20261121/results/structured_all_truth_predictions.tsv', sep='\t')
for g, x in S.groupby('group'): src[('structured', g)] = pd.DataFrame(dict(truth=x.true_class.values, call=call(x.prob_hard.values, x.prob_soft.values)))
def conf(h):
    T = sorted(h.truth.unique()); return T, np.array([[(h.call[h.truth == t] == c).mean() for c in CALLS] for t in T])
def acc(q, M):
    A = np.vstack([M.T, 1000 * np.ones(M.shape[0])]); p, _ = nnls(A, np.concatenate([q, [1000.]])); return p / p.sum()
def share(T, p):
    i, j = T.index('hard'), T.index('soft'); return p[i] / (p[i] + p[j]) if p[i] + p[j] > 0 else np.nan
qv = lambda c: np.array([(c == k).mean() for k in CALLS])
rng = np.random.default_rng(20261205); rows = []; boot = []
for clade, (ga, gd) in PAIRS.items():
    Ea = H[H.group == ga].set_index(['chrom', 'start0']); Ed = H[H.group == gd].set_index(['chrom', 'start0'])
    key = Ea.index.intersection(Ed.index); Ea, Ed = Ea.loc[key], Ed.loc[key]; blk = Ea.block.values; ub = np.unique(blk); bix = {b: np.flatnonzero(blk == b) for b in ub}
    for source in ['discoal', 'structured']:
        pt = {}
        for g, E in ((ga, Ea), (gd, Ed)):
            T, M = conf(src[(source, g)]); q = qv(E.call.values); p = acc(q, M)
            raw = (q[0] / (q[0] + q[1])); pt[g] = (raw, share(T, p))
            rows.append(dict(clade=clade, group=g, confusion_source=source, n_windows=len(E), raw_hard_share=raw, corrected_hard_share=share(T, p),
                             **{f'p_{t}': v for t, v in zip(T, p)}, **{f'M_{t}_to_{c}': M[i, k] for i, t in enumerate(T) for k, c in enumerate(CALLS)}))
        for b in range(1000):
            ix = np.concatenate([bix[ub[k]] for k in rng.integers(0, len(ub), len(ub))]); r = {}
            for lab, g, E in (('anc', ga, Ea), ('der', gd, Ed)):
                h = src[(source, g)]; hb = h.groupby('truth', group_keys=False).apply(lambda x: x.sample(frac=1, replace=True, random_state=int(rng.integers(1e9))))
                T, M = conf(hb); q = qv(E.call.values[ix]); r[lab] = share(T, acc(q, M)); r[lab + '_raw'] = q[0] / (q[0] + q[1]) if q[0] + q[1] else np.nan
            boot.append(dict(clade=clade, confusion_source=source, b=b, **r))
R = pd.DataFrame(rows); R.to_csv(f'{O}/results/c1_corrected_current_rules.tsv', sep='\t', index=False)
Bt = pd.DataFrame(boot); Bt.to_csv(f'{O}/results/c1_corrected_current_rules_bootstrap.tsv.gz', sep='\t', index=False)
summ = []
for (clade, source), d in Bt.groupby(['clade', 'confusion_source']):
    for m, a, dd in (('raw', 'anc_raw', 'der_raw'), ('corrected', 'anc', 'der')):
        x = d[a] - d[dd]
        summ.append(dict(clade=clade, confusion_source=source, method=m, anc=d[a].median(), anc_lo=d[a].quantile(.025), anc_hi=d[a].quantile(.975),
                         der=d[dd].median(), der_lo=d[dd].quantile(.025), der_hi=d[dd].quantile(.975), anc_minus_der=x.median(), lo=x.quantile(.025), hi=x.quantile(.975), frac_anc_gt_der=(x > 0).mean()))
Sm = pd.DataFrame(summ); Sm.to_csv(f'{O}/results/c1_corrected_current_rules_summary.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print(R[['group', 'confusion_source', 'n_windows', 'raw_hard_share', 'corrected_hard_share']].round(3).to_string(index=False)); print(Sm.round(3).to_string(index=False))
