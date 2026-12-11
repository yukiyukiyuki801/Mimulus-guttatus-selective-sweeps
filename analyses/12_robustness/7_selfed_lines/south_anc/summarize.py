#!/usr/bin/env python3
"""summarise full vs no-G2+ vs random n=17 draws for South ancestral diPloSHIC.

Rules (project reporting rule): targets = full-group keep_primary (>=200 within-group SNPs, >=30% callable; H6 table),
identical target set for every subset; sweep window = P(hard)+P(soft) >= 0.9; type by 3-fold rule
(hard if P(hard) >= 3 P(soft), soft if P(soft) >= 3 P(hard), else ambiguous); hard share = H/(H+S).
Sensitivity: additionally require subset-reconstructed callability >= production threshold (0.1514) in all 11
subwindows for ALL 22 subsets (common callable set).
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]; B = ROOT.parents[1]
GROUP = 'south_anc_node1145_noSCH'
PROD = B / 'selection_scans/diploshic_single_cnn_s001_20261101/groups' / GROUP / 'production/results/empirical_predictions.tsv'
H6 = B / 'selection_scans/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv'
CLASSES = ['hard', 'neutral', 'soft', 'linkedSoft', 'linkedHard']
MINCALL = 0.1514


def label(ph, ps):
    sweep = (ph + ps) >= 0.9
    out = np.where(sweep, 'ambiguous', 'not_sweep').astype(object)
    out[sweep & (ph >= 3 * ps)] = 'hard'
    out[sweep & (ps >= 3 * ph)] = 'soft'
    return out


rows = []; comps = []
for c in range(1, 15):
    chrom = f'Chr_{c:02d}'; d = ROOT / 'runs' / chrom
    comps.append(json.loads((d / 'completion.json').read_text()))
    z = np.load(d / 'predictions.npz')
    keys = list(z['keys']); P = z['probability']; T = z['target_start0']; MC = z['min_callable']
    for i, k in enumerate(keys):
        df = pd.DataFrame({'chrom': chrom, 'start0': T, 'subset': k, **{f'prob_{n}': P[i, :, j] for j, n in enumerate(CLASSES)},
                           'subset_min_callable': MC[i]})
        rows.append(df)
pred = pd.concat(rows, ignore_index=True)
pred['central_sweep_score'] = pred.prob_hard + pred.prob_soft
pred['call'] = label(pred.prob_hard.to_numpy(), pred.prob_soft.to_numpy())

# Parity: full re-prediction vs current production probabilities.
prod = pd.read_csv(PROD, sep='\t').rename(columns={'target_start0': 'start0'})
full = pred[pred.subset == 'full'].merge(prod[['chrom', 'start0'] + [f'prob_{n}' for n in CLASSES]], on=['chrom', 'start0'], suffixes=('', '_prod'))
assert len(full) == len(prod) == (pred.subset == 'full').sum()
parity = float(np.max(np.abs(full[[f'prob_{n}' for n in CLASSES]].to_numpy() - full[[f'prob_{n}_prod' for n in CLASSES]].to_numpy())))
calls_agree = bool((label(full.prob_hard.to_numpy(), full.prob_soft.to_numpy()) == label(full.prob_hard_prod.to_numpy(), full.prob_soft_prod.to_numpy())).all())

h6 = pd.read_csv(H6, sep='\t'); h6 = h6[h6.group == GROUP][['chrom', 'start0', 'keep_primary']]
pred = pred.merge(h6, on=['chrom', 'start0'], how='left'); assert pred.keep_primary.notna().all()
pred['keep_primary'] = pred.keep_primary.astype(bool)
wide_call = pred.pivot_table(index=['chrom', 'start0'], columns='subset', values='call', aggfunc='first')
wide_mc = pred.pivot_table(index=['chrom', 'start0'], columns='subset', values='subset_min_callable')
keep = pred[pred.subset == 'full'].set_index(['chrom', 'start0']).keep_primary.reindex(wide_call.index)
allcall = (wide_mc >= MINCALL).all(1)
subsets = ['full', 'noG2plus'] + sorted(s for s in wide_call.columns if s.startswith('draw'))

summ = []
for tset, sel in [('keep_primary', keep), ('keep_primary_and_all_subsets_callable', keep & allcall)]:
    W = wide_call[sel]; ref = W['full']
    for s in subsets:
        x = W[s]; H = int((x == 'hard').sum()); S = int((x == 'soft').sum()); A = int((x == 'ambiguous').sum())
        fs = ref != 'not_sweep'
        summ.append(dict(target_set=tset, subset=s, kind=('draw' if s.startswith('draw') else s), targets=int(sel.sum()),
                         sweep_windows=H + S + A, hard=H, soft=S, ambiguous=A,
                         hard_share=H / (H + S) if H + S else np.nan,
                         agree_all_targets=float((x == ref).mean()),
                         full_sweeps_still_sweep=float((x[fs] != 'not_sweep').mean()),
                         full_sweeps_same_call=float((x[fs] == ref[fs]).mean()),
                         full_hard_still_hard=float((x[ref == 'hard'] == 'hard').mean()),
                         full_soft_still_soft=float((x[ref == 'soft'] == 'soft').mean()),
                         subset_sweeps_also_full_sweep=float((ref[x != 'not_sweep'] != 'not_sweep').mean()) if (x != 'not_sweep').any() else np.nan))
summ = pd.DataFrame(summ)

# Where does no-G2+ fall in the draw distribution?
pos = []
for tset in summ.target_set.unique():
    t = summ[summ.target_set == tset]; dr = t[t.kind == 'draw']; ng = t[t.subset == 'noG2plus'].iloc[0]; fu = t[t.subset == 'full'].iloc[0]
    for m in ['sweep_windows', 'hard', 'soft', 'ambiguous', 'hard_share', 'agree_all_targets', 'full_sweeps_same_call']:
        v = dr[m].to_numpy(float)
        pos.append(dict(target_set=tset, metric=m, full=fu[m], noG2plus=ng[m], draw_mean=v.mean(), draw_sd=v.std(ddof=1),
                        draw_min=v.min(), draw_q025=np.quantile(v, .025), draw_median=np.median(v), draw_q975=np.quantile(v, .975), draw_max=v.max(),
                        n_draws=len(v), draws_below_noG2plus=int((v < ng[m]).sum()), draws_equal=int((v == ng[m]).sum()),
                        draws_above_noG2plus=int((v > ng[m]).sum()),
                        noG2plus_percentile=float(((v < ng[m]).sum() + 0.5 * (v == ng[m]).sum()) / len(v) * 100)))
pos = pd.DataFrame(pos)

out = ROOT / 'results'
pred.drop(columns=[]).to_csv(out / 'per_window_probabilities_all_subsets.tsv.gz', sep='\t', index=False)
wide_call.assign(keep_primary=keep, all_subsets_callable=allcall).reset_index().to_csv(out / 'per_window_calls_wide.tsv.gz', sep='\t', index=False)
summ.to_csv(out / 'summary_by_subset.tsv', sep='\t', index=False)
pos.to_csv(out / 'noG2plus_vs_draws.tsv', sep='\t', index=False)
# transition table full -> noG2plus on keep_primary
W = wide_call[keep]
pd.crosstab(W['full'], W['noG2plus']).to_csv(out / 'transition_full_to_noG2plus.tsv', sep='\t')
qa = dict(full_reprediction_vs_production_max_abs_prob_diff=parity, full_reprediction_calls_identical_to_production=calls_agree,
          full_feature_max_abs_diff_vs_production=max(c['full_feature_max_abs_diff_vs_production'] for c in comps),
          full_feature_nan_patterns_identical=all(c['full_feature_nan_pattern_identical'] for c in comps),
          targets_total=int(len(wide_call)), keep_primary=int(keep.sum()), keep_primary_and_all_subsets_callable=int((keep & allcall).sum()),
          noG2plus_targets_below_callability=int((keep & (wide_mc['noG2plus'] < MINCALL)).sum()),
          compute_seconds=sum(c['seconds'] for c in comps))
(out / 'QA.json').write_text(json.dumps(qa, indent=2) + '\n')
print(json.dumps(qa, indent=2))
print(summ[summ.kind != 'draw'].to_string()); print(pos.to_string())
