"""diPloSHIC accuracy on each group's 1,500 discoal held-out model-selection histories (300 per
true class; evaluation1500/heldout_predictions.tsv; frozen own-group CNN) under the CURRENT calling rule.
AUC (rank-based): sweep (true hard + soft) vs non-sweep (neutral + linked) using P(H)+P(S); hard vs soft among true hard / soft using
P(H) / (P(H)+P(S)). Confusion: true class (hard, soft, linked hard, linked soft, neutral) x call (hard, soft, ambiguous: P(H)+P(S) >= 0.9
with the 3-fold rule; not a sweep: < 0.9), row fractions."""
import json, numpy as np, pandas as pd
from scipy.stats import rankdata
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; O = f'{SS}/robustness_current_rules_20261205'
ACTIVE = json.load(open(f'{SS}/diploshic_active_group_results_20261110.json'))['groups']
gl = {'north_anc_node672': 'North anc', 'north_der_node968': 'North der', 'south_anc_node1145_noSCH': 'South anc', 'south_der_node1194': 'South der', 'coast_anc_node997': 'Coast anc', 'coast_der_node1057': 'Coast der'}
def auc(score, y):
    r = rankdata(score); n1 = y.sum(); n0 = len(y) - n1; return (r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
A, C = [], []
for g, info in ACTIVE.items():
    h = pd.read_csv(f"{info['root']}/results/evaluation1500/heldout_predictions.tsv", sep='\t'); h = h[h.role == 'model_selection']
    sw = h.prob_hard + h.prob_soft; ys = h.true_class.isin(['hard', 'soft']).values
    hs = h[ys]; yh = (hs.true_class == 'hard').values
    A.append(dict(group=gl[g], n=len(h), AUC_sweep_vs_nonsweep=auc(sw.values, ys), AUC_hard_vs_soft=auc((hs.prob_hard / (hs.prob_hard + hs.prob_soft)).values, yh)))
    call = np.where(sw < .9, 'not a sweep', np.where(h.prob_hard >= 3 * h.prob_soft, 'hard', np.where(h.prob_soft >= 3 * h.prob_hard, 'soft', 'ambiguous')))
    for t in ['hard', 'soft', 'linkedHard', 'linkedSoft', 'neutral']:
        m = (h.true_class == t).values
        for c in ['hard', 'soft', 'ambiguous', 'not a sweep']: C.append(dict(group=gl[g], true_class=t, call=c, n=int((call[m] == c).sum()), fraction=(call[m] == c).mean()))
A = pd.DataFrame(A); C = pd.DataFrame(C)
A.to_csv(f'{O}/results/diploshic_heldout_AUC.tsv', sep='\t', index=False); C.to_csv(f'{O}/results/diploshic_heldout_confusion_current_rule.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print(A.round(3).to_string(index=False)); print(C.pivot_table(index=['group', 'true_class'], columns='call', values='fraction').round(2).to_string())
# Symmetric 4x4 confusion (user request): true hard / soft / linked / neutral vs argmax predicted class with linkedHard + linkedSoft merged.
S4 = []
for g, info in ACTIVE.items():
    h = pd.read_csv(f"{info['root']}/results/evaluation1500/heldout_predictions.tsv", sep='\t'); h = h[h.role == 'model_selection']
    m4 = lambda x: np.where(pd.Series(x).str.startswith('linked'), 'linked', x)
    t4, p4 = m4(h.true_class.values), m4(h.predicted_class.values)
    for t in ['hard', 'soft', 'linked', 'neutral']:
        for p in ['hard', 'soft', 'linked', 'neutral']:
            S4.append(dict(group=gl[g], true_class=t, predicted=p, n=int(((t4 == t) & (p4 == p)).sum()), fraction=((p4 == p) & (t4 == t)).sum() / (t4 == t).sum()))
S4 = pd.DataFrame(S4); S4.to_csv(f'{O}/results/diploshic_heldout_confusion_4class_argmax.tsv', sep='\t', index=False)
print(S4.pivot_table(index=['group', 'true_class'], columns='predicted', values='fraction').round(2).to_string())
