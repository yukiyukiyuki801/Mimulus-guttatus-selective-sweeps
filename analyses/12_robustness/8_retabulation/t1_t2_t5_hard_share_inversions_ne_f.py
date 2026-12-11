#!/usr/bin/env python3
"""re-tabulation of earlier hypothesis tests under the CURRENT reporting rules.
Task 1: hard share by window rule, six groups. Task 2: B12 inversions (Kollar et al. 2025 intervals, +-0.5 Mb, as in
hardsoft_colonization_hypotheses_20261112/software/b12_inversions_approx.py). Task 5: B8 (Ne) and B9 (F) tables re-joined with
current-rule hard shares (Ne and F values do not depend on windows and are copied unchanged from B8/B9).
Input targets: H6_targets_with_SNP_counts.tsv (own-group 50-kb targets, frozen diPloSHIC probabilities, keep_primary = S>=200 & callable>=0.30).
Rules: argmax = original five-class predicted_class; 3-fold: support = P(hard)+P(soft) >= cutoff; hard if P(hard) >= 3 P(soft),
soft if P(soft) >= 3 P(hard), else ambiguous. Hard share = hard/(hard+soft); exact (Clopper-Pearson) binomial 95% CI, which treats
windows as independent (they are not fully: neighbouring targets share 550-kb contexts), so CIs are optimistic."""
import json, numpy as np, pandas as pd
from scipy.stats import binomtest, spearmanr
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
H = f'{SS}/hardsoft_colonization_hypotheses_20261112/results'
OUT = f'{SS}/current_rule_retabulation_20261207/results'
G = ['north_anc_node672', 'north_der_node968', 'south_anc_node1145_noSCH', 'south_der_node1194', 'coast_anc_node997', 'coast_der_node1057']
LAB = dict(zip(G, ['North anc', 'North der', 'South anc', 'South der', 'Coast anc', 'Coast der']))
T = pd.read_csv(f'{H}/H6_targets_with_SNP_counts.tsv', sep='\t')
T['keep'] = T.keep_primary.astype(str) == 'True'
T['support'] = T.prob_hard + T.prob_soft


def typ3(d, cut):
    d = d[d.support >= cut]
    return np.where(d.prob_hard >= 3 * d.prob_soft, 'hard', np.where(d.prob_soft >= 3 * d.prob_hard, 'soft', 'ambiguous')), d


def count(d, rule):
    if rule.startswith('argmax'):
        t = d.predicted_class.values; amb = 0
    else:
        cut = float(rule.split('_')[1]); t, d = typ3(d, cut); amb = int((t == 'ambiguous').sum())
    h, s = int((t == 'hard').sum()), int((t == 'soft').sum())
    r = dict(n_targets=len(d) if not rule.startswith('argmax') else len(t), hard=h, soft=s, ambiguous=amb)
    if h + s:
        ci = binomtest(h, h + s).proportion_ci(method='exact'); r.update(hard_share=h / (h + s), ci_low=ci.low, ci_high=ci.high)
    else:
        r.update(hard_share=np.nan, ci_low=np.nan, ci_high=np.nan)
    return r


RULES = [('a_argmax_nofilter', 'argmax', False), ('b_argmax_filter', 'argmax', True),
         ('c_P0.7_3fold_filter', 'fold_0.7', True), ('d_P0.9_3fold_filter', 'fold_0.9', True),
         ('c0_P0.7_3fold_nofilter', 'fold_0.7', False), ('d0_P0.9_3fold_nofilter', 'fold_0.9', False)]
rows = []
for g in G:
    d0 = T[T.group == g]
    for name, rule, filt in RULES:
        d = d0[d0.keep] if filt else d0
        rows.append(dict(group=g, label=LAB[g], rule=name, snp_filter=filt, eligible_targets=len(d), **count(d, rule)))
R1 = pd.DataFrame(rows)
R1.loc[R1.rule.str.contains('argmax'), 'ambiguous'] = np.nan
R1 = R1.drop(columns='n_targets')
R1.to_csv(f'{OUT}/hard_share_by_rule.tsv', sep='\t', index=False)
# check against H19 reference
ref = pd.read_csv(f'{H}/H19_diploshic_current_rules_counts.tsv', sep='\t')
chk = R1[R1.rule == 'd_P0.9_3fold_filter'].set_index('label')[['hard', 'soft', 'ambiguous']].astype(int)
ref = ref.set_index('g').rename(columns={'Freq.hard': 'hard', 'Freq.soft': 'soft', 'Freq.ambiguous': 'ambiguous'})[['hard', 'soft', 'ambiguous']]
h19_match = bool((chk.loc[ref.index] == ref).all().all())
assert h19_match, (chk, ref)

# ---- Task 2: B12 inversions
INV = {'inv_chr5A': ('Chr_05', 13650670, 17847181), 'inv_chr8A': ('Chr_08', 850429, 7604769), 'inv_chr14A': ('Chr_14', 5329939, 7791197)}
BUF = 500000
def which(c, s):
    for k, (ch, a, b) in INV.items():
        if c == ch and s + 50000 > a - BUF and s < b + BUF: return k
    return ''
T['inversion'] = [which(c, s) for c, s in zip(T.chrom, T.start0)]
rows = []
for g in G:
    d0 = T[(T.group == g) & T.keep]
    for cut in (0.9, 0.7):
        for scope, d in (('all', d0), ('outside_inversions', d0[d0.inversion == '']), ('inside_inversions', d0[d0.inversion != ''])) + tuple((k, d0[d0.inversion == k]) for k in INV):
            rows.append(dict(group=g, label=LAB[g], support_cutoff=cut, scope=scope, eligible_targets=len(d), **count(d, f'fold_{cut}')))
B12 = pd.DataFrame(rows).drop(columns='n_targets')
B12.to_csv(f'{OUT}/B12_inversions_hard_share_current_rules.tsv', sep='\t', index=False)

# ---- Task 5: B8 / B9 with current hard shares (P>=0.9, filter)
hs = R1[R1.rule == 'd_P0.9_3fold_filter'].set_index('group')
hs7 = R1[R1.rule == 'c_P0.7_3fold_filter'].set_index('group')
B8 = pd.read_csv(f'{H}/B8_Ne_vs_hard_share.tsv', sep='\t').rename(columns={'hard_share': 'old_hard_share_argmax'})
B9 = pd.read_csv(f'{H}/B9_inbreeding_vs_hard_share.tsv', sep='\t').rename(columns={'hard_share': 'old_hard_share_argmax'})
for B in (B8, B9):
    B.insert(1, 'label', B.group.map(LAB))
    B.insert(3, 'hard_share_P0.9_filter', B.group.map(hs.hard_share)); B.insert(4, 'hard_share_P0.7_filter', B.group.map(hs7.hard_share))
B8.to_csv(f'{OUT}/B8_Ne_vs_current_hard_share.tsv', sep='\t', index=False)
B9.to_csv(f'{OUT}/B9_inbreeding_vs_current_hard_share.tsv', sep='\t', index=False)
cor = []
for nm, B, cols in (('B8', B8, ['hmNe_20k_100k', 'hmNe_100k_250k', 'hmNe_0k_250k']), ('B9', B9, ['F_group'])):
    for c in cols:
        for hcol in ('old_hard_share_argmax', 'hard_share_P0.9_filter', 'hard_share_P0.7_filter'):
            r = spearmanr(B[c], B[hcol]); cor.append(dict(test=nm, variable=c, hard_share=hcol, n_groups=6, spearman_rho=r.correlation, p=r.pvalue))
pd.DataFrame(cor).to_csv(f'{OUT}/B8_B9_spearman_descriptive.tsv', sep='\t', index=False)
json.dump(dict(status='complete', analysis='', H19_reproduced=h19_match), open(f'{OUT}/t1_t2_t5_completion.json', 'w'), indent=1)
pd.set_option('display.width', 250)
print(R1.round(3).to_string(index=False)); print(B12[B12.scope.isin(['all', 'outside_inversions', 'inside_inversions'])].round(3).to_string(index=False))
print(B8.round(3).to_string(index=False)); print(B9.round(3).to_string(index=False)); print(pd.DataFrame(cor).round(3).to_string(index=False))
