"""H7 (24 Nov 2026): diPloSHIC detection and typing accuracy in the same form as the HaploSweep table.
Detection: P(hard)+P(soft) >= cutoff (0.9 = user high-confidence; 0.7 sensitivity). Typing among detected: shared rule, hard if
P(hard)/P(soft) >= 3, soft if P(soft)/P(hard) >= 3, else ambiguous. Two simulation panels, frozen predictions only:
(1) discoal model-selection panel, 300/class (group's own single-population demography = training demography);
(2) structured SLiM chosen backgrounds (diploshic_structured_neutral_20261121), 500/truth (neutral/hard/soft)."""
import json, pandas as pd, numpy as np
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; W = f'{SS}/hardsoft_colonization_hypotheses_20261112'
act = json.load(open(f'{SS}/diploshic_active_group_results_20261110.json'))['groups']
frames = []
for g, v in act.items():
    d = pd.read_csv(f"{v['root']}/results/evaluation1500/heldout_predictions.tsv", sep='\t'); d = d[d.role == 'model_selection']
    frames.append(d.assign(group=g, panel='discoal (training demography)'))
s = pd.read_csv(f'{SS}/diploshic_structured_neutral_20261121/results/structured_all_truth_predictions.tsv', sep='\t')
frames.append(s.assign(panel='structured SLiM (chosen backgrounds)'))
D = pd.concat(frames, ignore_index=True)
rows = []
for cut in (0.9, 0.7):
    det = (D.prob_hard + D.prob_soft) >= cut
    typ = np.where(D.prob_hard >= 3 * D.prob_soft, 'hard', np.where(D.prob_soft >= 3 * D.prob_hard, 'soft', 'ambiguous'))
    X = D.assign(detected=det, typed=np.where(det, typ, 'not_detected'))
    for (panel, g, t), x in X.groupby(['panel', 'group', 'true_class']):
        n = len(x); dd = x[x.detected]
        rows.append(dict(cutoff=cut, panel=panel, group=g, truth=t, n=n, detected=len(dd), detected_frac=len(dd) / n,
                         typed_hard=int((dd.typed == 'hard').sum()), typed_soft=int((dd.typed == 'soft').sum()), typed_ambiguous=int((dd.typed == 'ambiguous').sum()),
                         correct_among_detected=(int((dd.typed == t).sum()) / len(dd)) if t in ('hard', 'soft') and len(dd) else np.nan))
R = pd.DataFrame(rows); R.to_csv(f'{W}/results/H7_diploshic_detection_typing.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
for cut in (0.9,):
    for panel in R.panel.unique():
        print('==', panel, 'cutoff', cut)
        r = R[(R.cutoff == cut) & (R.panel == panel)]
        out = []
        for g, x in r.groupby('group'):
            x = x.set_index('truth'); f = lambda t, c: x.loc[t, c] if t in x.index else np.nan
            out.append(dict(group=g, hard_detected=f'{f("hard","detected")}/{f("hard","n")} ({100*f("hard","detected_frac"):.0f}%)', hard_correct=round(100*f('hard', 'correct_among_detected')),
                            soft_detected=f'{f("soft","detected")}/{f("soft","n")} ({100*f("soft","detected_frac"):.0f}%)', soft_correct=round(100*f('soft', 'correct_among_detected')),
                            neutral_FP=f'{100*f("neutral","detected_frac"):.1f}%', linked_FP=(f'{100*(f("linkedHard","detected")+f("linkedSoft","detected"))/(f("linkedHard","n")+f("linkedSoft","n")):.1f}%' if 'linkedHard' in x.index else '')))
        print(pd.DataFrame(out).to_string(index=False))
