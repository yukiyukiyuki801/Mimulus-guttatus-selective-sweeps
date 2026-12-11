"""H6 (23 Nov 2026): diPloSHIC hard/soft proportions after removing SNP-poor / poorly callable targets.

Per group, each current non-overlapping 50-kb diPloSHIC target (empirical_predictions_all_groups.tsv) is joined to the same group's
exact 50-kb window of the physical H12 scan (h12_discoal_fixed50kb_20261120 inputs, stat H, start == target start0), which gives
S = within-group segregating SNPs in the existing all-131 phase after the SNPable mask, and the callable fraction of the window.
Primary rule (moderate, user-requested 'not too strict'): keep S >= 200 and callable >= 0.30 (the user's earlier >= 200-SNP rule, about
the lowest 5% of windows, plus H12's own callability rule). Sensitivities: S >= 100; S >= group 10th percentile; callable >= 0.30 only.
Reports per group and argmax class: windows before/after, fraction removed, hard share among hard+soft, and the P(hard)+P(soft) >= 0.7
selection-window subset. Writes the eligible target list for H5's filtered rerun."""
import json, numpy as np, pandas as pd
from pathlib import Path
SS = Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans')
W = SS / 'hardsoft_colonization_hypotheses_20261112'
src = json.load(open(SS / 'h12_structured_six_scales_20261121/design/empirical_sources.json'))
E = pd.read_csv(SS / 'diploshic_six_group_comparison_20261110/results/empirical_predictions_all_groups.tsv', sep='\t')
parts = []
for g, e in E.groupby('group'):
    d = pd.concat([pd.read_csv(p, sep='\t') for p in src[f'{g}__BP50000']])
    d = d[d.stat == 'H'][['chrom', 'start', 'S', 'callable_fraction']].rename(columns={'start': 'start0'})
    m = e.merge(d, on=['chrom', 'start0'], how='left'); parts.append(m)
M = pd.concat(parts, ignore_index=True)
assert M.S.notna().mean() > .99, M.S.isna().sum()
M['p10'] = M.groupby('group').S.transform(lambda x: x.quantile(.10))
rules = {'primary_S200_call30': (M.S >= 200) & (M.callable_fraction >= .30),
         'S100_call30': (M.S >= 100) & (M.callable_fraction >= .30),
         'S_ge_group_p10_call30': (M.S >= M.p10) & (M.callable_fraction >= .30),
         'call30_only': M.callable_fraction >= .30}
rows = []
for rule, keep in rules.items():
    for g, d in M.assign(keep=keep.fillna(False)).groupby('group'):
        for sel, dd in [('all', d), ('score_ge_0.7', d[d.central_sweep_score >= .7])]:
            r = dict(rule=rule, group=g, subset=sel, targets_before=len(dd), targets_after=int(dd.keep.sum()))
            for c in ['hard', 'soft', 'neutral', 'linkedHard', 'linkedSoft']:
                b, a = int((dd.predicted_class == c).sum()), int(((dd.predicted_class == c) & dd.keep).sum())
                r[f'{c}_before'] = b; r[f'{c}_after'] = a; r[f'{c}_removed_frac'] = round(1 - a / b, 3) if b else None
            for when in ['before', 'after']:
                h, s = r[f'hard_{when}'], r[f'soft_{when}']
                r[f'hard_share_{when}'] = round(h / (h + s), 3) if h + s else None
            rows.append(r)
R = pd.DataFrame(rows)
R.to_csv(W / 'results/H6_snp_poor_filter_summary.tsv', sep='\t', index=False)
M.assign(keep_primary=rules['primary_S200_call30'].fillna(False).values)[['group', 'chrom', 'start0', 'end0', 'predicted_class', 'prob_hard', 'prob_soft',
    'central_sweep_score', 'S', 'callable_fraction', 'keep_primary']].to_csv(W / 'results/H6_targets_with_SNP_counts.tsv', sep='\t', index=False)
cols = ['group', 'hard_before', 'hard_after', 'hard_removed_frac', 'soft_before', 'soft_after', 'soft_removed_frac', 'neutral_removed_frac',
        'hard_share_before', 'hard_share_after']
for rule in rules:
    print('==', rule); print(R[(R.rule == rule) & (R.subset == 'all')][cols].to_string(index=False))
print('== primary, P(hard)+P(soft) >= 0.7'); print(R[(R.rule == 'primary_S200_call30') & (R.subset == 'score_ge_0.7')][cols].to_string(index=False))
