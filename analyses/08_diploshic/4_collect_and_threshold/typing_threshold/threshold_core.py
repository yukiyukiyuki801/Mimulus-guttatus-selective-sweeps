"""Shared count-based metrics; rejects remain missed true selected histories."""
import math
import numpy as np
from scipy.spatial import cKDTree


def wilson(k,n):
    if not n:return None,None
    z=1.959963984540054;p=k/n;den=1+z*z/n;mid=(p+z*z/(2*n))/den
    half=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return max(0,mid-half),min(1,mid+half)


def metrics(y,calls,common):
    y=np.asarray(y);calls=np.asarray(calls);result=[]
    for label,truth in [('hard','HARD'),('soft','SOFT')]:
        accepted=calls==label;n=int(accepted.sum());correct=int((y[accepted]==truth).sum());total=int((y==truth).sum())
        lo,hi=wilson(correct,n)
        result.append(dict(common,type=label,accepted=n,correct=correct,true_type_N=total,
            precision=correct/n if n else None,precision_Wilson025=lo,precision_Wilson975=hi,
            recall=correct/total if total else 0,F1=2*correct/(total+n) if total+n else 0,
            false_from_neutral=int((accepted&(y=='NEUTRAL')).sum()),
            false_from_other_selected_type=int((accepted&np.isin(y,['HARD','SOFT'])&(y!=truth)).sum()),
            false_from_linked=int((accepted&np.isin(y,['LINKEDHARD','LINKEDSOFT'])).sum()),
            all_histories=len(y),detected=int(np.isin(calls,['hard','soft','ambiguous','unsupported']).sum()),
            ambiguous=int((calls=='ambiguous').sum()),unsupported=int((calls=='unsupported').sum()),
            not_detected=int((calls=='not_detected').sum()),unassessable=int((calls=='unassessable').sum())))
    return result


def cnn_labels(p,hard_cutoff,soft_cutoff,selection_score=None):
    score=p[:,0]+p[:,2] if selection_score is None else selection_score
    out=np.full(len(p),'not_detected',object);keep=score>.9;out[keep]='ambiguous'
    out[keep&(p[:,0]>p[:,2])&(p[:,0]>=hard_cutoff*p[:,2])]='hard'
    out[keep&(p[:,2]>p[:,0])&(p[:,2]>=soft_cutoff*p[:,0])]='soft'
    return out


def neighbors(reference,points,geometry,radius):
    ref=reference[reference.cls.isin(['HARD','SOFT'])].dropna(subset=['X12','X2X1'])
    scale=np.ones(2)
    if geometry=='garud_variance_scaled':
        scale=np.maximum(np.std(ref[['X12','X2X1']].to_numpy(),axis=0,ddof=0),1e-12)
    x=points[['X12','X2X1']].to_numpy();good=np.isfinite(x).all(1);counts=[];totals=[]
    for truth in ['HARD','SOFT']:
        a=ref[ref.cls==truth][['X12','X2X1']].to_numpy()/scale;totals.append(len(a));n=np.zeros(len(x),int)
        if len(a) and good.any():n[good]=cKDTree(a).query_ball_point(x[good]/scale,radius,return_length=True,workers=1)
        counts.append(n)
    return dict(good=good,hard=counts[0],soft=counts[1],Nhard=totals[0],Nsoft=totals[1])


def h12_labels(x,near,threshold,hard_cutoff,soft_cutoff,minimum_neighbors=1,geometry='garud_variance_scaled'):
    good=near['good'];detect=good&(np.asarray(x)>threshold)
    out=np.full(len(x),'not_detected',object);out[~good]='unassessable';out[detect]='ambiguous'
    nh,ns=near['hard'],near['soft'];ph=nh/max(near['Nhard'],1);ps=ns/max(near['Nsoft'],1)
    supported=detect&((nh+ns)>=minimum_neighbors)&(near['Nhard']>0)&(near['Nsoft']>0)
    if geometry=='harris_raw':supported&=(nh>0)&(ns>0)
    out[detect&~supported]='unsupported'
    # Strict preference keeps equal-density evidence ambiguous even at cutoff1.
    out[supported&(ph>ps)&(ph>=hard_cutoff*ps)]='hard'
    out[supported&(ps>ph)&(ps>=soft_cutoff*ph)]='soft'
    if not np.isfinite(threshold):out[good]='unassessable'
    return out


def metric_curve_choice(rows,grid,minimum=3):
    """One finite threshold shared across strata, selected without empirical data."""
    candidates=[]
    for cutoff in grid:
        if cutoff<minimum:continue
        rr=[r for r in rows if float(r['cutoff'])==float(cutoff)]
        assert rr
        candidates.append(dict(cutoff=float(cutoff),macro_F1=float(np.mean([r['F1'] for r in rr])),
            macro_recall=float(np.mean([r['recall'] for r in rr])),
            macro_precision_zero_if_no_calls=float(np.mean([r['precision'] if r['precision'] is not None and np.isfinite(r['precision']) else 0 for r in rr])),
            strata=len(rr),strata_with_calls=sum(r['accepted']>0 for r in rr),accepted=sum(r['accepted'] for r in rr)))
    # Recall breaks F1 ties, then favor the simpler smaller threshold.
    best=max(candidates,key=lambda r:(r['macro_F1'],r['macro_recall'],-r['cutoff']))
    return best,candidates
