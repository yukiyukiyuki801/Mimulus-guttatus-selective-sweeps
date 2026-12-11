#!/usr/bin/env python3
"""task 6: B1 shared standing variation under the current window rules.
Reuses the per-marker B1 frequencies of hardsoft_colonization_hypotheses_20261112 (b1_b3_allele_origin_geneflow.py:
highest-Hudson-FST Relate-dated marker per window, Porch-polarized derived allele frequency in the focal and partner group from
the all-131 Beagle phase with originally missing genotypes removed). Marker frequencies do not depend on which windows are selected,
so they are reused unchanged. Partner categories as the original pd.cut bins (common = f_partner > 0.10). Test as in the original B1 table (B1_focal_enriched_alleles_soft_vs_hard.tsv): focal-enriched derived
alleles (f_focal - f_partner >= 0.2); share with partner frequency >= 0.10 ('common') in hard vs soft windows; Fisher exact test
(two-sided) of common, soft vs hard. Only the window set/labels change: target keep_primary (H6), P(hard)+P(soft) >= 0.9 (0.7
sensitivity), 3-fold typing. Markers are mapped to targets via task_id -> chrom/start0 (as t3)."""
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
H = f'{SS}/hardsoft_colonization_hypotheses_20261112/results'
OUT = f'{SS}/current_rule_retabulation_20261207/results'
R = pd.read_csv(f'{H}/B1_marker_partner_frequency.tsv.gz', sep='\t')
win = pd.concat([pd.read_csv(f'{SS}/relate_north_current_windows_20261107/results/candidate_mutation_ages.tsv', sep='\t', usecols=['task_id', 'target', 'chrom', 'start0']).assign(pair='north'),
                 pd.read_csv(f'{SS}/relate_coast_south_extension_20261110/coast/results/marker_observations.tsv', sep='\t', usecols=['task_id', 'target', 'chrom', 'start0']).assign(pair='coast'),
                 pd.read_csv(f'{SS}/relate_coast_south_extension_20261110/south/results/marker_observations.tsv', sep='\t', usecols=['task_id', 'target', 'chrom', 'start0']).assign(pair='south')]
                ).drop_duplicates(['pair', 'target', 'task_id']).rename(columns={'chrom': 'win_chrom'})
n0 = len(R); R = R.merge(win, on=['pair', 'target', 'task_id'], how='left'); assert len(R) == n0 and R.start0.notna().all() and (R.win_chrom == R.chrom).all()
T = pd.read_csv(f'{H}/H6_targets_with_SNP_counts.tsv', sep='\t'); T['keep'] = T.keep_primary.astype(str) == 'True'
R = R.merge(T[['group', 'chrom', 'start0', 'prob_hard', 'prob_soft', 'keep']].rename(columns={'group': 'focal'}), on=['focal', 'chrom', 'start0'], how='left')
assert R.prob_hard.notna().all()
R['support'] = R.prob_hard + R.prob_soft
R['type3'] = np.where(R.prob_hard >= 3 * R.prob_soft, 'hard', np.where(R.prob_soft >= 3 * R.prob_hard, 'soft', 'ambiguous'))
R['enriched'] = (R.f_focal - R.f_partner) >= 0.2
R['common'] = R.partner_state == 'common_ge0.10'; R['absent'] = R.partner_state == 'absent'  # original pd.cut bins: common = f_partner > 0.10
R.to_csv(f'{OUT}/B1_per_marker_with_current_rules.tsv.gz', sep='\t', index=False)
rows = []
for rule, cut, filt in (('old_argmax_nofilter', None, False), ('P0.9_3fold_filter', .9, True), ('P0.7_3fold_filter', .7, True)):
    for (p, t), d0 in R[R.enriched & R.f_partner.notna()].groupby(['pair', 'target'], sort=False):
        if cut is None: d, col = d0, 'window_class'
        else: d, col = d0[(d0.support >= cut) & d0.keep], 'type3'
        h, s = d[d[col] == 'hard'], d[d[col] == 'soft']
        r = dict(rule=rule, pair=p, target=t, n_hard=len(h), n_soft=len(s),
                 partner_common_hard=h.common.mean() if len(h) else np.nan, partner_common_soft=s.common.mean() if len(s) else np.nan,
                 partner_absent_hard=h.absent.mean() if len(h) else np.nan, partner_absent_soft=s.absent.mean() if len(s) else np.nan,
                 n_common_hard=int(h.common.sum()), n_common_soft=int(s.common.sum()))
        if len(h) and len(s):
            OR, pv = fisher_exact([[int(s.common.sum()), int((~s.common).sum())], [int(h.common.sum()), int((~h.common).sum())]])
            r.update(fisher_OR_common_soft_vs_hard=OR, fisher_p=pv)
        rows.append(r)
S = pd.DataFrame(rows)
# parity: the old-argmax rows must reproduce the original B1 table
O = pd.read_csv(f'{H}/B1_focal_enriched_alleles_soft_vs_hard.tsv', sep='\t')
chk = S[S.rule == 'old_argmax_nofilter'].merge(O, on=['pair', 'target'], suffixes=('', '_orig'))
for c in ('n_hard', 'n_soft', 'partner_common_hard', 'partner_common_soft', 'fisher_p'):
    assert np.allclose(chk[c].astype(float), chk[c + '_orig'].astype(float), equal_nan=True), c
S.to_csv(f'{OUT}/B1_shared_standing_current_rules.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print('old-rule parity with original B1 table: OK'); print(S.round(3).to_string(index=False))
