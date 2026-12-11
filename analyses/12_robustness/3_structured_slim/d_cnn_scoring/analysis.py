"""Native feature/scoring parity and all-five-class neutral false-call audit."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import resource_helpers as H


def feature_module(g):
    return H.module('native_features_'+g,Path(H.read(H.ROOT/'design/models.json')[g]['feature_source']))


def extract(g,info,family,truth='NEUTRAL'):
    p=Path(info['library'])/f'runs/family_{family["index"]:05d}'/truth
    meta=H.read(p/'status.json');assert meta['state']=='complete' and meta['group']==g and meta['cls'] in [truth,truth+'_100']
    with np.load(p/'genotypes_full.npz') as z:pos=z['positions'].astype(np.int64);gt=z['genotypes'].astype(np.int8)
    assert gt.shape==(len(pos),info['sample_diploids'],2)
    donors=H.read(info['donors']);rng=np.random.default_rng(family['seed']+11);donor=donors[int(rng.integers(len(donors)))]
    with np.load(donor['path']) as z:mask=np.unpackbits(z['callable_mask_packed'])[:550000].astype(bool);eg=z['genotypes']
    # This is production/U1 order, not a changed neutral demographic history.
    keep=(pos>=0)&(pos<550000);pos,gt=pos[keep],gt[keep]
    keep=mask[pos];pos,gt=pos[keep],gt[keep].copy()
    gt[(eg[np.arange(len(gt))%len(eg)]<0).any(2)]=-1
    feature=feature_module(g);v=feature.vector(pos,gt,mask)
    _,_,effective=feature.filter_observations(pos,gt,mask)
    minimum=float(effective.reshape(11,50000).mean(1).min())
    model=H.read(H.ROOT/'design/models.json')[g]
    record=dict(group=g,family=family['index'],role=family['role'],true_class=truth.lower(),seed=family['seed'],
                donor_path=donor['path'],genotype_source=str(p/'genotypes_full.npz'),
                genotype_source_sha256=H.digest(p/'genotypes_full.npz'),
                actual_min_callable_fraction=minimum,empirical_eligible=minimum>=model['min_callable_each_subwindow'],
                features_nonfinite=int((~np.isfinite(v)).sum()),source_background='selected_structured_SLiM',
                Q=info['Q'],selfing=info['selfing'],within_M=info['within_M'],
                s=meta.get('s_genic_unscaled'),f0_realized=meta.get('f0_realized'),
                fixation_age_generations=meta.get('tau_realized_generations'))
    return v,record


def worker(i):
    H.verify();c=H.case(i);g=c['group'];info=H.read(H.ROOT/'design/group_sources.json')[g]
    out=H.directory('worker',i);out.mkdir(parents=True,exist_ok=True);xx=[];records=[]
    for family in c['families']:
        for truth in ['NEUTRAL','HARD','SOFT']:
            payload=out/f'family_{family["index"]:05d}_{truth}.npz';mp=out/f'family_{family["index"]:05d}_{truth}.json'
            if payload.exists() and mp.exists():
                with np.load(payload) as z:v=z['features']
                meta=H.read(mp)
            else:
                v,meta=extract(g,info,family,truth)
                tmp=payload.with_name(payload.name+'.tmp.npz');np.savez_compressed(tmp,features=v);tmp.replace(payload);H.write(mp,meta)
            xx.append(v);records.append(meta)
    np.savez_compressed(out/'features.npz',features=np.asarray(xx))
    H.write(out/'records.json',records)
    H.write(out/'completion.json',dict(state='complete',group=g,neutral_histories=len(c['families']),all_truth_histories=len(records),new_simulations=0))


def model(g):
    import tensorflow as tf
    tf.config.threading.set_intra_op_parallelism_threads(1)
    tf.config.threading.set_inter_op_parallelism_threads(1)
    from keras.models import model_from_json
    info=H.read(H.ROOT/'design/models.json')[g];directory=Path(info['model_directory'])
    prep=H.read(directory/'preprocessing.json');training=H.module('native_training_'+g,Path(info['training_source']))
    network=model_from_json((directory/'model.json').read_text());network.load_weights(directory/'model.weights.h5')
    def predict(x):
        x=x.reshape(-1,12,11,1)
        x=training.standardize(training.impute(x,np.asarray(prep['feature_medians'])),prep['mean'],prep['std'])
        p=network.predict(x,batch_size=128,verbose=0)
        assert np.isfinite(p).all() and np.allclose(p.sum(1),1,atol=1e-5)
        return p
    return predict,prep['class_order']


def intervals(k,n):
    if not n:return None,None
    z=1.959963984540054;p=k/n;d=1+z*z/n;m=(p+z*z/(2*n))/d;h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return max(0.,m-h),min(1.,m+h)


def analyze(i):
    H.verify();R=H.ROOT;g=H.read(R/'design/contract.json')['groups'][i-1]
    predict,classes=model(g);info=H.read(R/'design/models.json')[g]
    with np.load(Path(info['root'])/'libraries/model_selection/neutral.npz') as z:baseline_x=z['features']
    bp=predict(baseline_x);bpred=np.asarray(classes)[bp.argmax(1)]
    expected=pd.read_csv(H.B/'selection_scans/diploshic_six_group_comparison_20261110/results/confusion.tsv',sep='\t')
    expected=expected[(expected.group==g)&(expected.true_class=='neutral')]
    for cls in classes:
        old=int(expected.loc[expected.predicted_class==cls,'n'].sum())
        assert int((bpred==cls).sum())==old,('Native CNN baseline parity failed',g,cls)
    xx=[];records=[]
    for c in H.cases():
        if c['group']!=g:continue
        p=H.directory('worker',c['id'])
        with np.load(p/'features.npz') as z:xx.append(z['features'])
        records+=H.read(p/'records.json')
    x=np.vstack(xx);assert len(x)==1500 and len({(r['family'],r['true_class']) for r in records})==1500
    p=predict(x);frame=pd.DataFrame(records);frame['predicted_class']=np.asarray(classes)[p.argmax(1)]
    frame['winning_score']=p.max(1)
    for j,cls in enumerate(classes):frame['prob_'+cls]=p[:,j]
    frame['central_sweep_score']=frame.prob_hard+frame.prob_soft
    baseline=pd.DataFrame(dict(group=g,true_class='neutral',family=np.arange(len(bp)),role='discoal_model_selection',
                               empirical_eligible=True,predicted_class=bpred,winning_score=bp.max(1),
                               central_sweep_score=bp[:,classes.index('hard')]+bp[:,classes.index('soft')]))
    for j,cls in enumerate(classes):baseline['prob_'+cls]=bp[:,j]
    out=H.directory('analyze',i);out.mkdir(parents=True,exist_ok=True)
    frame.to_csv(out/'structured_all_truth_predictions.tsv',sep='\t',index=False)
    confusion=[]
    for truth,v in frame.groupby('true_class'):
        assert len(v)==500
        for cls in classes:
            n=int((v.predicted_class==cls).sum());lo,hi=intervals(n,len(v))
            confusion.append(dict(group=g,true_class=truth,predicted_class=cls,N=len(v),n=n,fraction=n/len(v),Wilson025=lo,Wilson975=hi))
    pd.DataFrame(confusion).to_csv(out/'structured_NHS_confusion.tsv',sep='\t',index=False)
    from sklearn.metrics import roc_auc_score
    selected=frame.true_class.isin(['hard','soft']);known=frame[selected]
    hs=known.prob_soft/(known.prob_hard+known.prob_soft+1e-12)
    H.write(out/'structured_transfer_metrics.json',dict(
        selection_vs_neutral_AUC=float(roc_auc_score(selected,frame.central_sweep_score)),
        hard_vs_soft_AUC=float(roc_auc_score(known.true_class=='soft',hs)),
        central_three_truth_accuracy=float((frame.predicted_class==frame.true_class).mean()),
        scope='Only available neutral/centralhard/centralsoft truths; not full5stateaccuracy; current frozen5output CNN'))
    frame=frame[frame.true_class=='neutral'].copy();assert len(frame)==500
    frame.to_csv(out/'structured_neutral_predictions.tsv',sep='\t',index=False)
    baseline.to_csv(out/'discoal_neutral_baseline_predictions.tsv',sep='\t',index=False)
    rows=[]
    for background,df in [('structured',frame),('discoal',baseline)]:
        scopes={'all':df}
        if background=='structured':scopes.update(empirical_eligible=df[df.empirical_eligible],library_heldout=df[df.role=='library_heldout'])
        for scope,v in scopes.items():
            for cutoff in H.read(R/'design/contract.json')['supports']:
                retained=v[v.winning_score>=cutoff]
                for cls in classes+['central_hard_or_soft']:
                    n=int(retained.predicted_class.isin(['hard','soft']).sum()) if cls=='central_hard_or_soft' else int((retained.predicted_class==cls).sum())
                    lo,hi=intervals(n,len(v))
                    rows.append(dict(group=g,background=background,scope=scope,winning_score_cutoff=cutoff,
                        predicted_class=cls,N_neutral=len(v),retained_any_class=len(retained),n=n,
                        fraction_all_neutral=n/len(v) if len(v) else None,
                        fraction_retained=n/len(retained) if len(retained) else None,Wilson025=lo,Wilson975=hi))
    pd.DataFrame(rows).to_csv(out/'false_call_rates.tsv',sep='\t',index=False)
    H.write(out/'completion.json',dict(state='complete',group=g,structured_neutral_histories=500,
        discoal_neutral_baseline_histories=len(bp),exact_current_CNN_neutral_confusion_parity=True,
        source_models_unchanged=True,new_training=False))


def compare(i):
    H.verify();R=H.ROOT
    for name in ['false_call_rates','structured_neutral_predictions','discoal_neutral_baseline_predictions','structured_all_truth_predictions','structured_NHS_confusion']:
        df=pd.concat([pd.read_csv(H.directory('analyze',j)/(name+'.tsv'),sep='\t') for j in range(1,7)],ignore_index=True)
        df.to_csv(R/'results'/(name+'.tsv'),sep='\t',index=False)
    d=pd.read_csv(R/'results/false_call_rates.tsv',sep='\t')
    d[(d.scope=='all')&(d.winning_score_cutoff==0)].to_csv(R/'results/primary_all_five_class_false_calls.tsv',sep='\t',index=False)
    out=H.directory('compare',i);out.mkdir(parents=True,exist_ok=True)
    H.write(out/'completion.json',dict(state='complete',groups=6,structured_neutral_histories=3000))
