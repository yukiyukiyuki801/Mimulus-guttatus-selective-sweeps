"""range-expansion simulations (C4b v4: calibrated stepping-stone expansion with native SLiM
selfing; N4 neutral, B4 one new beneficial mutation at colonisation, C4 standing variant favoured in outer demes) re-tabulated with
the CURRENT rules from the saved per-run frozen-CNN probabilities (hardsoft_colonization_hypotheses_20261112/work/c4b/calls_*.tsv;
no new simulations or predictions). Call: P(H)+P(S) >= 0.9, typed by the 3-fold rule (simulated windows have no SNP-poor filter).
Per region x sample set (anc_core, der_local, der_pooled, der_random): fraction called sweep, hard / soft / ambiguous, hard share.
Real comparison from H6 (kept targets): fraction of windows that are sweeps, and hard share."""
import glob, numpy as np, pandas as pd
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; W = f'{SS}/hardsoft_colonization_hypotheses_20261112'; O = f'{SS}/robustness_current_rules_20261205'
rows = []
for s, lab in [('N4', 'neutral expansion'), ('B4', 'new mutation at colonisation'), ('C4', 'standing variant')]:
    fs = [f for f in glob.glob(f'{W}/work/c4b/calls_{s}_*.tsv') if 't900' not in f and 't999' not in f]
    d = pd.concat(pd.read_csv(f, sep='\t') for f in fs)
    d['set2'] = d['sample'].str.replace(r'_\d+$', '', regex=True).str.replace(r'random\d+', 'random', regex=True)
    sw = d.p_hard + d.p_soft
    d['call'] = np.where(sw < .9, 'none', np.where(d.p_hard >= 3 * d.p_soft, 'hard', np.where(d.p_soft >= 3 * d.p_hard, 'soft', 'ambiguous')))
    for (reg, ss), g in d.groupby(['region', 'set2']):
        c = g.call.value_counts(); n = len(g); h, so = c.get('hard', 0), c.get('soft', 0)
        rows.append(dict(scenario=lab, run_set=s, region=reg, sample_set=ss, n=n, frac_sweep=(n - c.get('none', 0)) / n, frac_hard=h / n, frac_soft=so / n,
                         frac_ambiguous=c.get('ambiguous', 0) / n, hard_share=h / (h + so) if h + so else np.nan))
S = pd.DataFrame(rows)
H = pd.read_csv(f'{W}/results/H6_targets_with_SNP_counts.tsv', sep='\t'); H = H[H.keep_primary.astype(str) == 'True']
H['call'] = np.where(H.central_sweep_score < .9, 'none', np.where(H.prob_hard >= 3 * H.prob_soft, 'hard', np.where(H.prob_soft >= 3 * H.prob_hard, 'soft', 'ambiguous')))
for g, x in H.groupby('group'):
    c = x.call.value_counts(); n = len(x); h, so = c.get('hard', 0), c.get('soft', 0)
    S = pd.concat([S, pd.DataFrame([dict(scenario='real data', run_set='real', region=g.split('_')[0], sample_set=('anc_core' if '_anc_' in g else 'der_pooled'), n=n,
        frac_sweep=(n - c.get('none', 0)) / n, frac_hard=h / n, frac_soft=so / n, frac_ambiguous=c.get('ambiguous', 0) / n, hard_share=h / (h + so))])])
S.to_csv(f'{O}/results/c4b_expansion_current_rules.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print(S[S.sample_set.isin(['anc_core', 'der_pooled'])].round(3).to_string(index=False))
