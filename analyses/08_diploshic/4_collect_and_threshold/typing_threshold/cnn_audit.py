"""Full six-group common-cutoff audit using discoal simulations only."""
from pathlib import Path
import numpy as np
import pandas as pd
import resource_helpers as H
from threshold_core import cnn_labels,metrics


CLASSES=['HARD','NEUTRAL','SOFT','LINKEDSOFT','LINKEDHARD']


def run(i):
    H.verify();cfg=H.read(H.ROOT/'design/contract.json');g=cfg['groups'][i-1]
    info=H.read(H.ROOT/'design/models.json')[g];root=Path(info['root'])
    original=H.module('original_CNN_score_loader',H.B/'selection_scans/diploshic_sliding50kb_step10kb_20261121/software/analysis.py')
    predict=original.network(g);xs=[];ys=[]
    for label,name in [('HARD','hard'),('NEUTRAL','neutral'),('SOFT','standing05'),('LINKEDSOFT','linkedStanding05'),('LINKEDHARD','linkedHard')]:
        with np.load(root/'libraries/early_stop'/f'{name}.npz') as z:x=z['features']
        assert len(x)==270;xs.append(x);ys += [label]*len(x)
    calibration=predict(np.vstack(xs));y=np.asarray(ys)
    with np.load(root/'results/evaluation1500/heldout_probabilities.npz') as z:
        test=z['probability'];ty=np.asarray(CLASSES)[z['truth']]
    out=H.directory('cnn',i);out.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(out/'probabilities.npz',calibration=calibration,calibration_truth=y,evaluation=test,evaluation_truth=ty)
    curves=[]
    for split,p,y in [('calibration',calibration,y),('evaluation',test,ty)]:
        for cutoff in cfg['grid']:
            calls=cnn_labels(p,cutoff,cutoff)
            curves+=metrics(y,calls,dict(group=g,split=split,cutoff=cutoff,method='CNN_score_odds'))
    H.table(out/'grid_performance.tsv',curves)
    # Evaluate every score breakpoint without a quadratic per-threshold loop.
    dense=[]
    for label,j,k,truth in [('hard',0,2,'HARD'),('soft',2,0,'SOFT')]:
        p=calibration;take=(p[:,0]+p[:,2]>.9)&(p[:,j]>p[:,k])
        odds=p[take,j]/np.maximum(p[take,k],1e-30);correct=(np.asarray(ys)[take]==truth)
        order=np.argsort(odds);odds=odds[order];correct=correct[order]
        values=np.unique(odds);n=len(odds);suffix=np.r_[np.cumsum(correct[::-1])[::-1],0]
        for cutoff in values:
            a=int(np.searchsorted(odds,cutoff,'left'));pred=n-a;tp=int(suffix[a])
            dense.append(dict(group=g,type=label,cutoff=float(cutoff),accepted=pred,correct=tp,
                true_type_N=270,precision=tp/pred if pred else None,recall=tp/270,F1=2*tp/(270+pred)))
    H.table(out/'all_calibration_breakpoints.tsv',dense)
    H.write(out/'completion.json',dict(state='complete',group=g,calibration_histories=1350,evaluation_histories=1500,
        structured_SLiM_used=False,CNN_weights_changed=False))
