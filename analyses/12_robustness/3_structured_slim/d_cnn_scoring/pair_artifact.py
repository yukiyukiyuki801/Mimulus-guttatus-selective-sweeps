"""Check feasibility of observed hard/soft differences under frozen error rates."""
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.optimize import linprog

root = Path(__file__).resolve().parents[1]
original = root.parent / 'diploshic_six_group_comparison_20261110/results'
sim = pd.read_csv(root/'results/structured_NHS_confusion.tsv', sep='\t')
old = pd.read_csv(original/'confusion.tsv', sep='\t')
obs = pd.read_csv(original/'empirical_fractions.tsv', sep='\t')
obs = obs[(obs.universe=='common') & (obs.threshold==0)]
central = ['hard','soft']
classes = central + ['neutral','linkedHard','linkedSoft']
rows=[]
def inputs(g, truths):
    key=old[old.group==g].pivot(index='true_class',columns='predicted_class',values='fraction')
    actual=sim[sim.group==g].pivot(index='true_class',columns='predicted_class',values='fraction')
    key.update(actual)
    y=obs[obs.group==g].set_index('class_name').loc[central,'fraction'].to_numpy()
    return key.loc[truths,central].to_numpy().T,y

for clade in ['North','South','Coast']:
    pair=obs[obs.clade==clade].set_index('status').group
    for truths in [central+['neutral'],classes]:
        A,a=inputs(pair['Ancestral'].iloc[0],truths)
        D,d=inputs(pair['Derived'].iloc[0],truths)
        if clade=='North' and truths==classes:
            bound=linprog(-D[1],A_ub=D[[0]],b_ub=[d[0]],A_eq=[np.ones(len(truths))],b_eq=[1.],bounds=(0,None),method='highs')
            assert bound.success
            rows.append(dict(clade=clade,test='der_max_soft_rate_at_observed_hard_cap',truths=','.join(truths),upper=-bound.fun))
        # Gap-only and simultaneous absolute-rate matching, same truth composition.
        for label,M,y in [('difference_only',D-A,d-a),('both_absolute_rates',np.vstack([A,D]),np.r_[a,d])]:
            n=len(truths)
            fit=linprog([0.]*n+[1.],A_ub=np.column_stack((np.vstack([M,-M]),-np.ones(2*len(y)))),b_ub=np.r_[y,-y],A_eq=[([1.]*n+[0.])],b_eq=[1.],bounds=(0,None),method='highs')
            assert fit.success
            row=dict(clade=clade,test=label,truths=','.join(truths),observed_hard_delta=d[0]-a[0],observed_soft_delta=d[1]-a[1],min_max_rate_error=fit.x[-1],weights=','.join(f'{x:.6f}' for x in fit.x[:-1]))
            rows.append(row)
        # Allow independent amounts of neutral and linked background and total selection.
        # If observed rates are feasible, extrema of hard/(hard+soft) occur at vertices.
        for group,M,y in [('anc',A,a),('der',D,d)]:
            T=np.vstack([np.ones(len(truths)),M]);b=np.r_[1.,y];shares=[]
            for idx in combinations(range(len(truths)),3):
                X=T[:,idx]
                if np.linalg.matrix_rank(X)<3: continue
                w=np.zeros(len(truths));w[list(idx)]=np.linalg.solve(X,b)
                if w.min()>=-1e-9 and w[:2].sum()>1e-8: shares.append(w[0]/w[:2].sum())
            rows.append(dict(clade=clade,test=group+'_absolute_true_hard_share',truths=','.join(truths),lower=min(shares,default=np.nan),upper=max(shares,default=np.nan)))
out=pd.DataFrame(rows);out.to_csv(root/'results/pair_artifact_feasibility.tsv',sep='\t',index=False)
print(out.to_string(index=False))
