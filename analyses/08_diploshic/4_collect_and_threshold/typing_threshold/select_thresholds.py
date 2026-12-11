"""Choose exactly one hard and one soft threshold, shared by all six groups."""
import numpy as np
import pandas as pd
import resource_helpers as H
from threshold_core import cnn_labels,h12_labels,metrics,metric_curve_choice


def joint_grid(curves,grid):
    by={}
    for typ in ['hard','soft']:
        for cutoff in grid:
            d=curves[(curves.type==typ)&(curves.cutoff==cutoff)]
            by[typ,cutoff]=dict(F1=float(d.F1.mean()),precision=float(d.precision.fillna(0).mean()),recall=float(d.recall.mean()),
                accepted=int(d.accepted.sum()),strata_with_calls=int((d.accepted>0).sum()),strata=len(d))
    rows=[]
    for hard in grid:
        for soft in grid:
            a,b=by['hard',hard],by['soft',soft]
            rows.append(dict(hard_cutoff=hard,soft_cutoff=soft,macro_class_F1=(a['F1']+b['F1'])/2,
                macro_precision=(a['precision']+b['precision'])/2,macro_recall=(a['recall']+b['recall'])/2,
                hard_precision=a['precision'],soft_precision=b['precision'],hard_recall=a['recall'],soft_recall=b['recall']))
    return rows


def choose(curves,method):
    cfg=H.read(H.ROOT/'design/contract.json');grid=cfg['grid'];rule={};details=[];alternatives=[]
    for typ in ['hard','soft']:
        own=curves[curves.type==typ].to_dict('records')
        best,allc=metric_curve_choice(own,grid,cfg['minimum_primary_type_evidence'])
        rule[typ]=best['cutoff'];details.append(dict(method=method,type=typ,**best))
        for precision in [.9,.95]:
            eligible=[r for r in allc if r['macro_precision_zero_if_no_calls']>=precision and r['strata_with_calls']==r['strata']]
            alt=max(eligible,key=lambda r:(r['macro_recall'],-r['cutoff'])) if eligible else None
            alternatives.append(dict(method=method,type=typ,target_macro_precision=precision,
                cutoff=alt['cutoff'] if alt else None,state='available_in_calibration' if alt else 'not_achieved_with_calls_in_all_strata'))
    return rule,details,alternatives,joint_grid(curves,grid)


def cnn_dense(groups):
    reports=[]
    for typ,j,k,truth in [('hard',0,2,'HARD'),('soft',2,0,'SOFT')]:
        arrays=[];unique=[]
        for i,g in enumerate(groups,1):
            with np.load(H.directory('cnn',i)/'probabilities.npz') as z:p=z['calibration'];y=z['calibration_truth']
            take=(p[:,0]+p[:,2]>.9)&(p[:,j]>p[:,k]);odds=p[take,j]/np.maximum(p[take,k],1e-30)
            good=(y[take]==truth);order=np.argsort(odds);odds=odds[order];good=good[order]
            arrays.append((odds,np.r_[np.cumsum(good[::-1])[::-1],0]));unique.extend(odds.tolist())
        cutoffs=np.unique(unique);nn=[];tt=[]
        for odds,suffix in arrays:
            index=np.searchsorted(odds,cutoffs,'left');nn.append(len(odds)-index);tt.append(suffix[index])
        n=np.asarray(nn);tp=np.asarray(tt);precision=np.divide(tp,n,out=np.zeros_like(tp,float),where=n>0)
        f1=2*tp/(270+n)
        for i,c in enumerate(cutoffs):
            reports.append(dict(type=typ,cutoff=float(c),macro_F1=float(f1[:,i].mean()),
                macro_precision_zero_if_no_calls=float(precision[:,i].mean()),macro_recall=float((tp[:,i]/270).mean()),
                strata_with_calls=int((n[:,i]>0).sum()),accepted=int(n[:,i].sum())))
    return reports


def cnn():
    cfg=H.read(H.ROOT/'design/contract.json');groups=cfg['groups'];out=H.directory('select',1);out.mkdir(parents=True,exist_ok=True)
    allcurves=pd.concat([pd.read_csv(H.directory('cnn',i)/'grid_performance.tsv',sep='\t') for i in range(1,7)],ignore_index=True)
    calibration=allcurves[allcurves.split=='calibration'].copy();assert calibration.groupby(['type','cutoff']).size().eq(6).all()
    rule,details,alternatives,pairgrid=choose(calibration,'CNN_score_odds')
    evaluated=[];confusion=[]
    for i,g in enumerate(groups,1):
        with np.load(H.directory('cnn',i)/'probabilities.npz') as z:p=z['evaluation'];y=z['evaluation_truth']
        calls=cnn_labels(p,rule['hard'],rule['soft'])
        evaluated+=metrics(y,calls,dict(group=g,method='CNN_score_odds',split='evaluation',hard_cutoff=rule['hard'],soft_cutoff=rule['soft']))
        for truth in sorted(set(y)):
            for label in ['hard','soft','ambiguous','not_detected']:
                confusion.append(dict(group=g,truth=truth,prediction=label,n=int(((y==truth)&(calls==label)).sum()),N=int((y==truth).sum())))
    allcurves.to_csv(H.ROOT/'results/CNN_grid_performance.tsv',sep='\t',index=False)
    H.table(H.ROOT/'results/CNN_all_threshold_pairs.tsv',pairgrid)
    H.table(H.ROOT/'results/CNN_selected_calibration.tsv',details)
    H.table(H.ROOT/'results/CNN_precision_target_alternatives.tsv',alternatives)
    H.table(H.ROOT/'results/CNN_selected_evaluation.tsv',evaluated);H.table(H.ROOT/'results/CNN_selected_confusion.tsv',confusion)
    pd.DataFrame(cnn_dense(groups)).to_csv(H.ROOT/'results/CNN_every_calibration_breakpoint.tsv.gz',sep='\t',index=False)
    H.write(H.ROOT/'results/CNN_shared_rule.json',dict(method='CNN_score_odds',score_odds=rule,
        groups=groups,one_rule_for_all_groups=True,selection_score_cutoff=.9,calibration_background='discoal_only',
        selection='Prespecified grid maximum equal-group mean class F1;dense breakpoints are diagnostic',
        no_group_disabling=True,not_Bayes_factors=True))
    H.write(out/'completion.json',dict(state='complete',method='CNN',rule=rule))


def h12():
    cfg=H.read(H.ROOT/'design/contract.json');out=H.directory('select',2);out.mkdir(parents=True,exist_ok=True)
    curves=pd.concat([pd.read_csv(H.directory('worker',c['id'])/'BF_grid_performance.tsv.gz',sep='\t') for c in H.cases()],ignore_index=True)
    primary=curves[(curves.background=='discoal_ideal')&(curves.scale.isin(['BP50000','K500']))&
        (curves.split=='calibration_CV')&(curves.neutral_quantile==.99)&(curves.geometry=='garud_variance_scaled')&
        (curves.radius==.1)&(curves.minimum_neighbors==1)].copy()
    assert primary.groupby(['type','cutoff']).size().eq(12).all()
    rule,details,alternatives,pairgrid=choose(primary,'H12_approximate_BF')
    evaluated=[];confusion=[]
    for c in H.cases():
        evidence=pd.read_csv(H.directory('worker',c['id'])/'neighbor_evidence.tsv.gz',sep='\t')
        evidence=evidence[evidence.split=='evaluation']
        thresholds=pd.read_csv(H.directory('worker',c['id'])/'fold_thresholds.tsv',sep='\t')
        thresholds=thresholds[thresholds.split=='evaluation']
        for bg,d in evidence.groupby('background'):
            near=dict(good=d.good.to_numpy(bool),hard=d.hard_neighbors.to_numpy(),soft=d.soft_neighbors.to_numpy(),
                Nhard=int(d.hard_reference_scorable.iloc[0]),Nsoft=int(d.soft_reference_scorable.iloc[0]))
            assert d.hard_reference_scorable.nunique()==d.soft_reference_scorable.nunique()==1
            y=d.truth.to_numpy()
            for q in cfg['H12_neutral_quantiles']:
                threshold=float(thresholds[(thresholds.background==bg)&(thresholds.neutral_quantile==q)].threshold.iloc[0])
                calls=h12_labels(d.X12.to_numpy(),near,threshold,rule['hard'],rule['soft'])
                common=dict(group=c['group'],scale=c['scale'],background=bg,neutral_quantile=q,
                    method='H12_approximate_BF',hard_cutoff=rule['hard'],soft_cutoff=rule['soft'])
                evaluated+=metrics(y,calls,common)
                for truth in ['HARD','SOFT','NEUTRAL']:
                    for label in ['hard','soft','ambiguous','unsupported','not_detected','unassessable']:
                        confusion.append(dict(common,truth=truth,prediction=label,n=int(((y==truth)&(calls==label)).sum()),N=int((y==truth).sum())))
    curves.to_csv(H.ROOT/'results/H12_BF_grid_performance.tsv.gz',sep='\t',index=False)
    H.table(H.ROOT/'results/H12_all_threshold_pairs.tsv',pairgrid)
    H.table(H.ROOT/'results/H12_selected_calibration.tsv',details)
    H.table(H.ROOT/'results/H12_precision_target_alternatives.tsv',alternatives)
    H.table(H.ROOT/'results/H12_selected_evaluation.tsv',evaluated);H.table(H.ROOT/'results/H12_selected_confusion.tsv',confusion)
    H.write(H.ROOT/'results/H12_shared_rule.json',dict(method='H12_approximate_neighborhood_BF',BF=rule,
        one_rule_for_all_groups=True,calibration='Discoal reference-only CV; equal six groups x two primary scales',
        primary_geometry='garud_variance_scaled',primary_radius=.1,primary_minimum_neighbors=1,
        final_rule_applied_without_retuning_to_other_scales_quantiles_and_structured_comparisons=True))
    H.write(out/'completion.json',dict(state='complete',method='H12',rule=rule))


def run(i):
    H.verify()
    (cnn if i==1 else h12)()
