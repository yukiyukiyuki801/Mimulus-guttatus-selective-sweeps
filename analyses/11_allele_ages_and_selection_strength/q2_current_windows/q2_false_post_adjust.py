"""Q7b false-'post' adjustment of the Q2 current-window results.
The full mixture correction p = (o - e)/(r - e) saturates at 1 in most groups because observed post fractions o exceed the simulated
recovery rate r of true post-split alleles (Q7b ages of young alleles are overestimated ~20-70x, so r is low). It is therefore not used.
Instead each group's observed post fraction is reduced by its simulated false-post rate e = P(called post | true pre-split allele)
(q7b_true_origin_by_group.tsv), i.e. the post fraction expected if every allele were pre-split. der - anc of (o - e) = raw difference
minus (e_der - e_anc); its 95% block-bootstrap interval is the raw interval shifted by the same constant (e is fixed)."""
import pandas as pd
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; O = f'{SS}/q2_clues2_current_windows_20261205'
S = pd.read_csv(f'{O}/results/Q2_current_windows_summary.tsv', sep='\t')
Q = pd.read_csv(f'{SS}/relate_age_recovery_presplit_20261123/results/q7b_true_origin_by_group.tsv', sep='\t')
e = {(p, f): v for p, f, t, v in zip(Q.pair, Q.focal, Q.true_origin, Q.post) if t == 'pre'}
S['anc_false_post_rate'] = [e[(p, 'anc')] for p in S.pair]; S['der_false_post_rate'] = [e[(p, 'der')] for p in S.pair]
S['anc_post_excess'] = S.anc_frac_post - S.anc_false_post_rate; S['der_post_excess'] = S.der_frac_post - S.der_false_post_rate
sh = S.der_false_post_rate - S.anc_false_post_rate
S['der_minus_anc_post_excess'] = S.der_minus_anc_frac_post - sh
S['der_minus_anc_post_excess_lo'] = S.der_minus_anc_frac_post_lo - sh; S['der_minus_anc_post_excess_hi'] = S.der_minus_anc_frac_post_hi - sh
S.to_csv(f'{O}/results/Q2_current_windows_summary.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
c = ['support_cutoff', 'recipe_role', 'pair', 'anc_n', 'der_n', 'anc_frac_post', 'der_frac_post', 'anc_false_post_rate', 'der_false_post_rate', 'der_minus_anc_post_excess', 'der_minus_anc_post_excess_lo', 'der_minus_anc_post_excess_hi',
     'anc_frac_private_young', 'der_frac_private_young', 'der_minus_anc_frac_private_young_lo', 'der_minus_anc_frac_private_young_hi']
print(S[S.type == 'all'][c].round(3).to_string(index=False))
