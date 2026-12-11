"""Q7b summary: how well does Relate (real-data settings) sort pre- vs post-split selected alleles?
For every finished run: the true selected SNP's origin (pre if true age > realized split), whether it was dated (segregating in the
sample, mapped, carrier rule), and the call under two rules: (a) the true realized split as a point; (b) the real-data rule with the
pair's FSC bootstrap split interval (pre if age lower95 > split upper95, post if age upper95 < split lower95, else ambiguous).
Also age accuracy: median log10(estimated median / true age), 95% interval coverage. Grouped by pair x focal group x class, and
pooled by true origin. Outputs results/q7b_*.tsv."""
import json, glob, numpy as np, pandas as pd
from pathlib import Path
R = Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/relate_age_recovery_presplit_20261123')
sys_path = str(R / 'software'); import sys; sys.path.insert(0, sys_path); import q7b_common as C
rows = []
for f in sorted(glob.glob(str(R / 'results/runs/case_*.json'))):
    r = json.load(open(f)); c = r['case']
    base = dict(case=c['id'], pair=c['pair'], focal=c['focal'], cls=c['cls'], status=r['status'])
    if r['status'] != 'simulated': rows.append(base); continue
    t = r['truth']; g = [x for x in r.get('targets', []) if x['kind'] == 'selected_site']; g = g[0] if g else {}
    sp = t['realized_split_generations']; lo, hi = C.PAIRS[c['pair']]['split_ci']
    true_age = g.get('true_age_generations', t.get('selected_true_age_generations'))
    d = dict(base, s=r['s'], fixation_age=t['fixation_age_generations'], present_shift=t['present_shift_generations'], realized_split=sp,
             true_age=true_age, true_origin=('pre' if true_age and true_age > sp else 'post') if true_age else None,
             dated=g.get('status') == 'dated', site_status=g.get('status', 'no_target'))
    if d['dated']:
        a_lo, a_med, a_hi = g['age_lower95'], g['age_median'], g['age_upper95']
        d.update(age_lo=a_lo, age_med=a_med, age_hi=a_hi, log10_ratio=np.log10(a_med / true_age), covered=a_lo <= true_age <= a_hi,
                 call_true_split='pre' if a_lo > sp else ('post' if a_hi < sp else 'ambiguous'),
                 call_FSC_CI='pre' if a_lo > hi else ('post' if a_hi < lo else 'ambiguous'))
    rows.append(d)
D = pd.DataFrame(rows); D.to_csv(R / 'results/q7b_runs.tsv', sep='\t', index=False)
S = D[D.status == 'simulated']
def summ(x):
    dd = x[x.dated]; o = dict(n=len(x), dated=len(dd), frac_dated=len(dd) / len(x) if len(x) else np.nan)
    for rule in ['call_FSC_CI', 'call_true_split']:
        for k in ['pre', 'post', 'ambiguous']: o[f'{rule}_{k}'] = (dd[rule] == k).mean() if len(dd) else np.nan
    o['median_log10_ratio'] = dd.log10_ratio.median() if len(dd) else np.nan; o['coverage95'] = dd.covered.mean() if len(dd) else np.nan
    return pd.Series(o)
A = S.groupby(['pair', 'focal', 'cls']).apply(summ, include_groups=False).reset_index(); A.to_csv(R / 'results/q7b_by_cell.tsv', sep='\t', index=False)
B = S.groupby(['cls', 'true_origin']).apply(summ, include_groups=False).reset_index(); B.to_csv(R / 'results/q7b_by_class_true_origin.tsv', sep='\t', index=False)
P = S[S.dated].groupby(['pair', 'focal', 'true_origin']).apply(lambda x: pd.Series(dict(n=len(x), pre=(x.call_FSC_CI == 'pre').mean(),
    post=(x.call_FSC_CI == 'post').mean(), ambiguous=(x.call_FSC_CI == 'ambiguous').mean())), include_groups=False).reset_index()
P.to_csv(R / 'results/q7b_true_origin_by_group.tsv', sep='\t', index=False)
# precision of calls: among dated calls 'pre' / 'post' (FSC-CI rule), fraction truly pre / post, per class mix as simulated
Q = S[S.dated].groupby('call_FSC_CI').true_origin.value_counts().unstack(fill_value=0); Q.to_csv(R / 'results/q7b_call_precision.tsv', sep='\t')
pd.set_option('display.width', 250); print(D.status.value_counts().to_string()); print(B.round(3).to_string(index=False)); print(P.round(2).to_string(index=False)); print(Q)
