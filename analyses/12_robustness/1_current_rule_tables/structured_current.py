"""structured SLiM histories (neutral / hard / soft, 500 per truth per group; 
diploshic_structured_neutral_20261121, own-group frozen CNN, native observation pipeline) re-scored with the CURRENT rule from the saved
probabilities: P(H)+P(S) >= 0.9, typed by the 3-fold rule. Reports, per group and true class, the fraction called hard / soft / ambiguous
/ not a sweep, and the hard share among typed calls. Empirically ineligible histories are kept (all 500) and also reported separately."""
import numpy as np, pandas as pd
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; O = f'{SS}/robustness_current_rules_20261205'
D = pd.read_csv(f'{SS}/diploshic_structured_neutral_20261121/results/structured_all_truth_predictions.tsv', sep='\t')
sw = D.prob_hard + D.prob_soft
D['call'] = np.where(sw < .9, 'not sweep', np.where(D.prob_hard >= 3 * D.prob_soft, 'hard', np.where(D.prob_soft >= 3 * D.prob_hard, 'soft', 'ambiguous')))
rows = []
for sub, X in [('all', D), ('empirically_eligible', D[D.empirical_eligible.astype(str) == 'True'])]:
    for (g, t), x in X.groupby(['group', 'true_class']):
        c = x.call.value_counts(); n = len(x); h, s = c.get('hard', 0), c.get('soft', 0)
        rows.append(dict(subset=sub, group=g, true_class=t, n=n, hard=h / n, soft=s / n, ambiguous=c.get('ambiguous', 0) / n, not_sweep=c.get('not sweep', 0) / n,
                         hard_share=h / (h + s) if h + s else np.nan))
S = pd.DataFrame(rows); S.to_csv(f'{O}/results/structured_sims_current_rule.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print(S[S.subset == 'all'].round(3).to_string(index=False))
