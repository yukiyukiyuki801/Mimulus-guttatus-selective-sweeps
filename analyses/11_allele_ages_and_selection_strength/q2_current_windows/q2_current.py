"""Q2 (pre/post-split origin of sweep alleles) rerun on the CURRENT sweep windows and
with the Q7b age-recovery correction.
Inputs (no new Relate runs): hardsoft_colonization_hypotheses_20261112/results/Q2_marker_origin.tsv (Relate-dated
Porch-derived alleles of the iSAFE top-1 and max-FST markers, interval rule vs each pair's FSC split CI, partner frequency from
original calls); current windows from H6_targets_with_SNP_counts.tsv (keep_primary: >= 200 SNPs and >= 30% callable;
P(H)+P(S) >= 0.9 primary, >= 0.7 sensitivity; type by the 3-fold rule). Markers kept only if the dated derived allele is the
focal-enriched allele (f_focal > f_partner; as q2b). Unique mutations counted once per group.
Q7b correction: observed post fraction o = p*r + (1-p)*e, with r = P(called post | true post) and e = P(called post | true pre)
for that focal group (relate_age_recovery_presplit_20261123/results/q7b_true_origin_by_group.tsv; FSC CI rule). Corrected
true post-split fraction p = (o - e) / (r - e), clipped to [0, 1]. der - anc differences: 1,000 bootstraps over 1-Mb blocks
(seed 20261205); the correction is applied inside each bootstrap replicate (recovery rates held fixed)."""
import numpy as np, pandas as pd
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; O = f'{SS}/q2_clues2_current_windows_20261205'
R = pd.read_csv(f'{SS}/hardsoft_colonization_hypotheses_20261112/results/Q2_marker_origin.tsv', sep='\t')
H = pd.read_csv(f'{SS}/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv', sep='\t')
H = H[H.keep_primary.astype(str) == 'True'].rename(columns={'group': 'focal', 'start0': 't50'})
H['type3'] = np.where(H.prob_hard >= 3 * H.prob_soft, 'hard', np.where(H.prob_soft >= 3 * H.prob_hard, 'soft', 'ambiguous'))
R = R.drop(columns=['central_sweep_score']).merge(H[['focal', 'chrom', 't50', 'central_sweep_score', 'type3']], on=['focal', 'chrom', 't50'], how='inner')
R = R[R.f_focal > R.f_partner].copy()
Q = pd.read_csv(f'{SS}/relate_age_recovery_presplit_20261123/results/q7b_true_origin_by_group.tsv', sep='\t')
rate = {(p, f, t): v for p, f, t, v in zip(Q.pair, Q.focal, Q.true_origin, Q.post)}
def corr(o, pair, tgt):
    r, e = rate[(pair, tgt, 'post')], rate[(pair, tgt, 'pre')]; return float(np.clip((o - e) / (r - e), 0, 1))
def summ(d, pair, tgt):
    o = (d.interval_assignment == 'post').mean()
    return dict(n=len(d), frac_post=o, frac_pre=(d.interval_assignment == 'pre').mean(), frac_post_corrected=corr(o, pair, tgt) if len(d) else np.nan,
                median_age_over_split=d.age_over_split.median(), frac_private_young=(d.origin == 'private_young').mean(), frac_shared_old=(d.origin == 'shared_old').mean())
rng = np.random.default_rng(20261205); rows = []; K = ['frac_post', 'frac_post_corrected', 'median_age_over_split', 'frac_private_young', 'frac_shared_old']
for cut in [0.9, 0.7]:
    for tsub in ['all', 'hard', 'soft', 'ambiguous']:
        m = (R.central_sweep_score >= cut) & ((R.type3 == tsub) if tsub != 'all' else True)
        for (rec, pair), d in R[m].groupby(['marker_recipe', 'pair']):
            d = d.drop_duplicates(['target', 'unique_mutation_id']); a, b = d[d.target == 'anc'], d[d.target == 'der']
            row = dict(support_cutoff=cut, type=tsub, recipe=rec, pair=pair)
            sa, sb = summ(a, pair, 'anc'), summ(b, pair, 'der')
            row.update({f'anc_{k}': v for k, v in sa.items()}); row.update({f'der_{k}': v for k, v in sb.items()})
            if len(a) >= 5 and len(b) >= 5:
                blocks = d.block.unique(); diffs = {k: [] for k in K}
                for _ in range(1000):
                    bs = pd.concat([d[d.block == x] for x in rng.choice(blocks, len(blocks), replace=True)])
                    A, B = bs[bs.target == 'anc'], bs[bs.target == 'der']
                    if len(A) < 3 or len(B) < 3: continue
                    xa, xb = summ(A, pair, 'anc'), summ(B, pair, 'der')
                    for k in K: diffs[k].append(xb[k] - xa[k])
                for k in K:
                    row[f'der_minus_anc_{k}'] = sb[k] - sa[k]; row[f'der_minus_anc_{k}_lo'] = np.nanquantile(diffs[k], .025); row[f'der_minus_anc_{k}_hi'] = np.nanquantile(diffs[k], .975)
            rows.append(row)
S = pd.DataFrame(rows); S['recipe_role'] = np.where(S.recipe == 'native_default_top1_iSAFE', 'primary', 'sensitivity_FST')
S.to_csv(f'{O}/results/Q2_current_windows_summary.tsv', sep='\t', index=False)
R.to_csv(f'{O}/results/Q2_current_windows_markers.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
c = ['pair', 'anc_n', 'der_n', 'anc_frac_post', 'der_frac_post', 'anc_frac_post_corrected', 'der_frac_post_corrected', 'der_minus_anc_frac_post_corrected', 'der_minus_anc_frac_post_corrected_lo', 'der_minus_anc_frac_post_corrected_hi',
     'anc_frac_private_young', 'der_frac_private_young', 'der_minus_anc_frac_private_young_lo', 'der_minus_anc_frac_private_young_hi']
for cut in [0.9, 0.7]:
    for rec in ['native_default_top1_iSAFE']:
        print('cut', cut); print(S[(S.support_cutoff == cut) & (S.type == 'all') & (S.recipe == rec)][c].round(3).to_string(index=False))
print(S[(S.support_cutoff == 0.9) & (S.recipe == 'native_default_top1_iSAFE')][['type', 'pair', 'anc_n', 'der_n', 'anc_frac_post_corrected', 'der_frac_post_corrected']].round(3).to_string(index=False))
