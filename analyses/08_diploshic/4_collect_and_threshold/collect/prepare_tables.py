"""Read-only six-classifier comparison; frozen1500-example evaluation only."""
from pathlib import Path
import collections,csv,hashlib,json,math,time
import numpy as np
from sklearn.metrics import roc_auc_score,roc_curve,confusion_matrix,precision_recall_fscore_support,average_precision_score

R=Path(__file__).resolve().parents[1];B=R.parents[1]
CLASSES=['hard','neutral','soft','linkedSoft','linkedHard']
DISPLAY=dict(hard='Hard',neutral='Neutral',soft='Soft',linkedSoft='Linked soft',linkedHard='Linked hard')
GROUPS=['coast_anc_node997','coast_der_node1057','north_anc_node672','north_der_node968','south_anc_node1145_noSCH','south_der_node1194']
THRESHOLDS=[0,.5,.6,.7,.8,.9,.95,.99]
PALETTE=dict(hard='#0072B2',soft='#D55E00',neutral='#969696',linkedHard='#92C5DE',linkedSoft='#F4A582',unassigned='#E7E7E7')
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def table(p,rows):
    keys=list(dict.fromkeys(k for row in rows for k in row));p=Path(p)
    with p.open('w') as f:
        w=csv.DictWriter(f,keys,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def write(p,q):Path(p).write_text(json.dumps(q,indent=2,allow_nan=False)+'\n')
def rows(p):return list(csv.DictReader(Path(p).open(),delimiter='\t'))
def meta(group):
    clade,status=group.split('_')[:2]
    return dict(group=group,clade=clade.title(),status='Ancestral' if status=='anc' else 'Derived',group_label=clade.title()+' '+('ancestral' if status=='anc' else 'derived'))
def wilson(k,n):
    if n==0:return None,None
    z=1.959963984540054;p=k/n;den=1+z*z/n;c=(p+z*z/2/n)/den;h=z*math.sqrt(p*(1-p)/n+z*z/4/n/n)/den;return c-h,c+h
def key(q):return q['chrom'],int(q['target_start0']),int(q['target_end0'])
def definitions(y,p):
    keep=np.isin(y,[0,1,2]);hs=np.isin(y,[0,2])
    yield 'Hard + Soft vs Neutral',y[keep]!=1,p[keep,0]+p[keep,2]
    yield 'Hard vs Soft',y[hs]==0,p[hs,0]/np.maximum(p[hs,0]+p[hs,2],1e-15)
    yield 'Central vs Neutral + Linked',np.isin(y,[0,2]),p[:,0]+p[:,2]
    for j,label in enumerate(CLASSES):yield DISPLAY[label]+' vs all other classes',y==j,p[:,j]

def main():
    registry_path=B/'selection_scans/diploshic_active_group_results_20261110.json';registry=read(registry_path);hashes={str(registry_path):sha(registry_path)}
    frames={};inventory=[];metrics=[];aucrows=[];rocrows=[];classrows=[];confusion=[];calibration=[];strata=[];accuracy=[];metrics_boot=[]
    for g in GROUPS:
        root=Path(registry['groups'][g]['root']);info=meta(g);e=root/'results/evaluation1500';complete=read(root/'results/completion.json')
        assert complete['state']=='complete' and complete['evaluation_role']=='model_selection' and complete['evaluated_histories']==1500 and not complete['extra_final_histories_used']
        paths=[root/'results/completion.json',root/'results/empirical_predictions.tsv',root/'results/frozen_empirical_probabilities.npz',root/'results/frozen_classifier.json',e/'heldout_probabilities.npz',e/'heldout_predictions.tsv',e/'metrics.json',e/'AUC.tsv',e/'parameter_strata.tsv',e/'bootstrap_accuracy.tsv',e/'provenance.json']
        hashes.update({str(p):sha(p) for p in paths})
        data=np.load(e/'heldout_probabilities.npz');y=data['truth'];p=data['probability'];pred=p.argmax(1);held=rows(e/'heldout_predictions.tsv')
        assert y.shape==(1500,) and p.shape==(1500,5) and np.array_equal(np.bincount(y,minlength=5),[300]*5)
        assert np.isfinite(p).all() and (p>=0).all() and np.allclose(p.sum(1),1,atol=2e-7)
        assert len(held)==1500 and all(q['role']=='model_selection' for q in held)
        assert np.array_equal([CLASSES.index(q['true_class']) for q in held],y)
        assert np.allclose(np.array([[float(q['prob_'+c]) for c in CLASSES] for q in held]),p,rtol=0,atol=0)
        cm=confusion_matrix(y,pred,labels=range(5));assert cm.tolist()==complete['metrics']['confusion_true_rows_predicted_columns']
        prec,rec,fscore,n=precision_recall_fscore_support(y,pred,labels=range(5),zero_division=0)
        ba=float(rec.mean());assert abs(ba-complete['metrics']['balanced_accuracy'])<1e-12
        for j,cls in enumerate(CLASSES):
            tp=int(cm[j,j]);called=int(cm[:,j].sum());rl,rh=wilson(tp,300);pl,ph=wilson(tp,called)
            classrows.append(dict(info,class_name=cls,class_label=DISPLAY[cls],true_n=300,predicted_n=called,recall=float(rec[j]),recall_low=rl,recall_high=rh,precision=float(prec[j]),precision_low=pl,precision_high=ph))
            for k,guess in enumerate(CLASSES):confusion.append(dict(info,true_class=cls,predicted_class=guess,n=int(cm[j,k]),fraction=float(cm[j,k]/300)))
        au={}
        stored={q['comparison']:float(q['AUC']) for q in rows(e/'AUC.tsv')}
        for comparison,truth,score in definitions(y,p):
            value=float(roc_auc_score(truth,score));au[comparison]=value
            if comparison in stored:assert abs(value-stored[comparison])<1e-12,(g,comparison,value,stored[comparison])
            aucrows.append(dict(info,comparison=comparison,n=len(truth),positive=int(truth.sum()),AUC=value,AP=float(average_precision_score(truth,score))))
            x,t,_=roc_curve(truth,score,drop_intermediate=True)
            rocrows += [dict(info,comparison=comparison,false_positive_rate=float(a),true_positive_rate=float(b)) for a,b in zip(x,t)]
        assert abs(au['Hard + Soft vs Neutral']-complete['metrics']['selection_vs_neutral_AUC'])<1e-12
        assert abs(au['Hard vs Soft']-complete['metrics']['hard_vs_soft_AUC'])<1e-12
        # Resampling existing heldout histories only. Same fixed class mixture,
        # no new simulator histories and no empirical probability calibration.
        rng=np.random.default_rng(20261101);byclass=[np.flatnonzero(y==j) for j in range(5)];boot=[]
        oldboot=rows(e/'bootstrap_accuracy.tsv')
        for b in range(1000):
            ii=np.concatenate([rng.choice(z,len(z),replace=True) for z in byclass]);yy=y[ii];pp=p[ii];bs=float((yy==pp.argmax(1)).mean())
            assert abs(bs-float(oldboot[b]['balanced_accuracy']))<1e-12
            keep=np.isin(yy,[0,1,2]);hs=np.isin(yy,[0,2])
            boot.append(dict(replicate=b,balanced_accuracy=bs,selection_AUC=float(roc_auc_score(yy[keep]!=1,pp[keep,0]+pp[keep,2])),hard_soft_AUC=float(roc_auc_score(yy[hs]==0,pp[hs,0]/np.maximum(pp[hs,0]+pp[hs,2],1e-15)))))
        for field,value in [('balanced_accuracy',ba),('selection_AUC',au['Hard + Soft vs Neutral']),('hard_soft_AUC',au['Hard vs Soft'])]:
            lo,hi=np.quantile([q[field] for q in boot],[.025,.975]);accuracy.append(dict(info,metric=field,value=value,lower95=float(lo),upper95=float(hi),bootstrap_replicates=1000))
        metrics_boot.extend(dict(info,**q) for q in boot)
        metrics.append(dict(info,n=1500,balanced_accuracy=ba,macro_precision=float(prec.mean()),macroF1=float(fscore.mean()),selection_AUC=au['Hard + Soft vs Neutral'],hard_soft_AUC=au['Hard vs Soft'],central_vs_neutral_linked_AUC=au['Central vs Neutral + Linked']))
        for q in rows(e/'calibration.tsv'):calibration.append(dict(info,**q))
        for q in rows(e/'parameter_strata.tsv'):strata.append(dict(info,**q))
        emp=rows(root/'results/empirical_predictions.tsv');ep=np.load(root/'results/frozen_empirical_probabilities.npz')['probability'].astype(float)
        assert len(emp)==len(ep) and ep.shape[1]==5 and np.isfinite(ep).all()
        # Completion metadata reports a nominal4694grid for North-derived;
        # all three actual frozen/TSV payloads consistently contain4693.
        if len(emp)!=complete['empirical_regions']:assert g=='north_der_node968' and len(emp)==4693 and complete['empirical_regions']==4694
        assert np.allclose(np.array([[float(q['prob_'+c]) for c in CLASSES] for q in emp]),ep,rtol=0,atol=0)
        assert np.array_equal([CLASSES.index(q['predicted_class']) for q in emp],ep.argmax(1))
        assert np.allclose([float(q['winning_score']) for q in emp],ep.max(1),rtol=0,atol=0)
        assert len({key(q) for q in emp})==len(emp)
        assert all(int(q['target_end0'])-int(q['target_start0'])==50000 and int(q['context_end0'])-int(q['context_start0'])==550000 and int(q['target_start0'])-int(q['context_start0'])==250000 for q in emp)
        assert all(float(q['min_callable_fraction'])>=.15 for q in emp)
        frames[g]={key(q):q for q in emp}
        flags=sum(q['outside_all_class99pct_feature_envelopes']=='True' for q in emp)
        inventory.append(dict(info,active_root=str(root),n_eligible=len(emp),declared_completion_windows=complete['empirical_regions'],minimum_mask_callable_fraction=min(float(q['min_callable_fraction']) for q in emp),outside_all_class99pct_feature_envelopes=flags,
            simulated_evaluation_n=1500,empirical_class_score_not_calibrated_correctness=True,weights_sha256=read(root/'results/frozen_classifier.json')['weights_sha256']))
    common=set.intersection(*(set(x) for x in frames.values()));union=set.union(*(set(x) for x in frames.values()));assert len(common)>0
    manifest=dict(groups=GROUPS,group_metadata=[meta(g) for g in GROUPS],class_order=CLASSES,class_display=DISPLAY,class_palette=PALETTE,clade_palette={'Coast':'#009E73','North':'#0072B2','South':'#CC79A7'},status_palette={'Ancestral':'#0072B2','Derived':'#D55E00'},thresholds=THRESHOLDS,
        threshold_rule='Originalfive-classargmaxkeptifwinning_score>=threshold;0meansnothreshold;unassignedremainsdistinctfromneutral',window_key=['chrom','target_start0','target_end0'],coordinate_system='0-basedhalf-open',window_bp=50000,context_bp=550000,n_common=len(common),n_union=len(union),same_six_group_universe=all(set(z)==common for z in frames.values()),extra_final_test_used=False,evaluation_role='model_selection')
    write(R/'design/comparison_manifest.json',manifest)
    table(R/'results/common_windows.tsv',[dict(chrom=k[0],start0=k[1],end0=k[2]) for k in sorted(common)])
    empirical=[];fractions=[];ratios=[];paired=[]
    for g in GROUPS:
        for k,row in frames[g].items():
            empirical.append(dict(meta(g),chrom=k[0],start0=k[1],end0=k[2],in_common_six_group=k in common,predicted_class=row['predicted_class'],winning_score=float(row['winning_score']),central_sweep_score=float(row['central_sweep_score']),feature_envelope_flag=row['outside_all_class99pct_feature_envelopes'],**{'prob_'+c:float(row['prob_'+c]) for c in CLASSES}))
        universes={'common':common,'group_eligible':set(frames[g])}
        for universe,keys in universes.items():
            rr=[frames[g][k] for k in keys];den=len(rr)
            for threshold in THRESHOLDS:
                cc=collections.Counter(q['predicted_class'] if float(q['winning_score'])>=threshold else 'unassigned' for q in rr)
                assert sum(cc.values())==den
                for cls in CLASSES+['unassigned']:fractions.append(dict(meta(g),universe=universe,threshold=threshold,threshold_label='All' if threshold==0 else f'>={threshold:g}',class_name=cls,n=cc[cls],denominator=den,fraction=cc[cls]/den))
                central=cc['hard']+cc['soft'];family=cc['hard']+cc['linkedHard']+cc['soft']+cc['linkedSoft']
                ratios.append(dict(meta(g),universe=universe,threshold=threshold,hard=cc['hard'],soft=cc['soft'],central_sweeps=central,all_eligible=den,retained=den-cc['unassigned'],
                    hard_fraction_all=cc['hard']/den,soft_fraction_all=cc['soft']/den,central_sweep_fraction_all=central/den,
                    hard_share_central=cc['hard']/central if central else None,soft_share_central=cc['soft']/central if central else None,
                    hard_soft_ratio=cc['hard']/cc['soft'] if cc['soft'] else None,
                    hard_family=cc['hard']+cc['linkedHard'],soft_family=cc['soft']+cc['linkedSoft'],hard_family_share=(cc['hard']+cc['linkedHard'])/family if family else None))
    for clade in ['Coast','North','South']:
        for threshold in THRESHOLDS:
            aa=next(q for q in ratios if q['clade']==clade and q['status']=='Ancestral' and q['universe']=='common' and q['threshold']==threshold)
            dd=next(q for q in ratios if q['clade']==clade and q['status']=='Derived' and q['universe']=='common' and q['threshold']==threshold)
            paired.append(dict(clade=clade,threshold=threshold,denominator_each=len(common),anc_hard=aa['hard'],der_hard=dd['hard'],anc_soft=aa['soft'],der_soft=dd['soft'],
                derived_minus_ancestral_hard_fraction=dd['hard_fraction_all']-aa['hard_fraction_all'],derived_minus_ancestral_soft_fraction=dd['soft_fraction_all']-aa['soft_fraction_all'],
                anc_hard_share_central=aa['hard_share_central'],der_hard_share_central=dd['hard_share_central']))
    for name,data in [('performance_metrics',metrics),('performance_intervals',accuracy),('performance_bootstrap',metrics_boot),('ROC',rocrows),('AUC',aucrows),('class_accuracy',classrows),('confusion',confusion),('calibration',calibration),('parameter_strata',strata),('input_inventory',inventory),('empirical_predictions_all_groups',empirical),('empirical_fractions',fractions),('empirical_ratios',ratios),('paired_anc_der_comparisons',paired)]:table(R/f'results/{name}.tsv',data)
    write(R/'design/input_hashes.json',hashes)
    summary=dict(state='tables_complete',time=time.time(),common_windows=len(common),union_windows=len(union),inventory=inventory,performance=metrics,
        empirical_ratios=[q for q in ratios if q['universe']=='common' and q['threshold'] in [0,.7,.9]],no_final2500_simulations=True,all_metrics_reproduced=True,all_frozen_NPZ_TSV_predictions_exact=True)
    write(R/'results/numerical_completion.json',summary)
    section='''The current six completed diPloSHIC classifiers are compared on their existing1,500held-out model_selection histories/group,300perclass,without generating extra test simulations or retraining. All metrics were independently reconstructed from frozen probabilities and match the original reports. The empirical comparison uses exact50-kb target coordinates with550-kb contexts; missing/low-score classifications are not relabelled neutral. Central hard/soft remain separate from linked hard/soft. Winning-score thresholds0(no threshold),0.5,0.6,0.7,0.8,0.9,0.95,0.99 are reported with counts and original eligible denominators. Classifier scores are not calibrated probabilities of empirical correctness. Numerical tables are complete; R figures and final QA are being prepared. Full root: selection_scans/diploshic_six_group_comparison_20261110/.'''
    (R/'results/central_md_section.md').write_text(section+'\n\nCommon eligible windows per group: '+str(len(common))+'; union: '+str(len(union))+'.\n')
    print(json.dumps(dict(state='tables_complete',common_windows=len(common),same_universe=manifest['same_six_group_universe'],performance=metrics)))
if __name__=='__main__':main()
