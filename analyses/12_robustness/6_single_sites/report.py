"""Matched local/mixed effects and current-rule simulated transfer diagnostics."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import resource_helpers as H
from pooling import OLD,RANGE,INPUT,META,CLASSES,calls,checked

MODES=['primary','legacy_argmax','gate0.7_odds3','gate0.9_odds10']


def fraction(n,d):
    return np.divide(n,d,out=np.full(np.shape(n),np.nan,float),where=np.asarray(d)>0)


def local_reports():
    summaries=[];effects=[];transitions=[]
    for case in H.read(H.ROOT/'design/local_cases.json'):
        out=H.directory('local',case['id']);geo=pd.read_csv(out/'geographic_sampling.tsv.gz',sep='\t')
        for design in ['local_site','local']:
            paths=sorted(out.glob(design+'_Chr_*.npz'))
            if not paths:continue
            probs=[];pool=[];exposure=[];common=[];chroms=[];starts=[];keys=None
            for p in paths:
                with np.load(p) as z:
                    if keys is None:keys=list(z['names']);sizes=z['n']
                    assert keys==list(z['names'])
                    probs.append(z['probability']);pool.append(z['full_probability']);exposure.append(z['min_callable']);common.append(z['common'])
                    starts.extend(z['targets']);chroms.extend([p.stem.split('_',2)[-1] if design=='local' else p.stem.split('_',3)[-1]]*len(z['targets']))
            # Chromosome identities are taken from the fixed filename suffix, not split prefixes.
            chroms=[]
            for p in paths:
                with np.load(p) as z:chroms.extend(['Chr_'+p.stem.rsplit('_',1)[1]]*len(z['targets']))
            probability=np.concatenate(probs,axis=1);pooled=np.concatenate(pool);exposure=np.concatenate(exposure,axis=1)
            common=np.concatenate(common);chroms=np.asarray(chroms);starts=np.asarray(starts)
            for local_index,key in enumerate(keys):
                if not key.startswith(('site_','local_')):continue
                tag=key.split('_',1)[1];n=int(sizes[local_index])
                controls=[j for j,k in enumerate(keys) if k.startswith('random') and
                    (k.startswith(f'random{n}_{tag}_') or (case['group']=='north_der_node968' and design=='local' and k.startswith('random12_')))]
                assert len(controls)==10,(case,design,key,len(controls))
                use=common&(exposure[[local_index]+controls]>=.15).all(0)
                assert use.any();block_keys=list(zip(chroms[use],starts[use]//1000000))
                unique=sorted(set(block_keys));block_lookup={v:j for j,v in enumerate(unique)};bi=np.array([block_lookup[v] for v in block_keys])
                strata={c:[j for j,b in enumerate(unique) if b[0]==c] for c in sorted(set(chroms[use]))}
                rng=np.random.default_rng(2026112200+case['id']*101+local_index)
                W=np.zeros((2000,len(unique)),int)
                for ii in strata.values():W[:,ii]=rng.multinomial(len(ii),np.repeat(1/len(ii),len(ii)),size=2000)
                local_geo=geo[(geo.design==design)&(geo.subset==key)];control_geo=geo[(geo.design==design)&geo.subset.isin([keys[j] for j in controls])]
                for mode in MODES:
                    l=calls(probability[[local_index]+controls][:,use],mode);f=calls(pooled[use],mode)
                    count={name:np.sum(l==name,axis=1) for name in ['hard','soft','ambiguous','not_detected','neutral','linkedHard','linkedSoft']}
                    sf=count['soft']/l.shape[1];ss=fraction(count['soft'],count['soft']+count['hard'])
                    for row_index,j in enumerate([local_index]+controls):
                        summaries.append(dict(case,design=design,unit=tag,subset=keys[j],kind='local' if row_index==0 else 'random',mode=mode,
                            diploids=n,eligible_windows=l.shape[1],soft_fraction=float(sf[row_index]),soft_share_typed=float(ss[row_index]),
                            **{name:int(v[row_index]) for name,v in count.items()}))
                    effect=dict(case,design=design,unit=tag,diploids=n,mode=mode,eligible_windows=l.shape[1],blocks=len(unique),
                        local_soft_fraction=float(sf[0]),mixed_soft_fraction=float(sf[1:].mean()),
                        mixed_minus_local_soft_fraction=float(sf[1:].mean()-sf[0]),
                        local_soft_share_typed=float(ss[0]),mixed_soft_share_typed=float(np.nanmean(ss[1:])) if np.isfinite(ss[1:]).any() else np.nan,
                        mixed_minus_local_soft_share=float(np.nanmean(ss[1:])-ss[0]) if np.isfinite(ss[1:]).any() else np.nan,
                        pooled_soft_fraction=float((f=='soft').mean()),pooled_soft_share_typed=float(fraction(np.sum(f=='soft'),np.sum(np.isin(f,['hard','soft'])))),
                        local_max_distance_km=float(local_geo.max_distance_km.max()),mixed_mean_distance_km=float(control_geo.mean_pair_distance_km.mean()),
                        fraction_random_draws_spanning_multiple_sites=float((control_geo.n_geographic_units>1).mean()),
                        control_draws=10,control_draws_without_typed_sweeps=int(np.isnan(ss[1:]).sum()))
                    if mode=='primary':
                        S=np.array([np.bincount(bi,weights=a=='soft',minlength=len(unique)) for a in l]).T
                        T=np.array([np.bincount(bi,weights=np.isin(a,['hard','soft']),minlength=len(unique)) for a in l]).T
                        N=np.bincount(bi,minlength=len(unique));boot_s=W@S;boot_t=W@T;boot_n=W@N
                        bsf=boot_s/boot_n[:,None];bss=fraction(boot_s,boot_t)
                        for name,v in [('soft_fraction',bsf),('soft_share',bss)]:
                            control_n=np.isfinite(v[:,1:]).sum(1);control_mean=fraction(np.nansum(v[:,1:],axis=1),control_n)
                            diff=control_mean-v[:,0];ok=np.isfinite(diff)
                            bounds=np.quantile(diff[ok],[.025,.975]) if ok.any() else [np.nan,np.nan]
                            effect[name+'_difference_CI025']=float(bounds[0]);effect[name+'_difference_CI975']=float(bounds[1]);effect[name+'_undefined_bootstraps']=int((~ok).sum())
                    effects.append(effect)
                    take=f=='soft'
                    for truth_key,a in [('local',l[0]),('random_mean',l[1:])]:
                        aa=a[take] if a.ndim==1 else a[:,take]
                        for label in ['hard','soft','ambiguous','not_detected','neutral','linkedHard','linkedSoft']:
                            transitions.append(dict(case,design=design,unit=tag,diploids=n,mode=mode,subset_kind=truth_key,
                                pooled_soft_windows=int(take.sum()),subset_prediction=label,
                                fraction=float((aa==label).mean()) if aa.size else np.nan))
    for name,data in [('local_subset_counts',summaries),('local_vs_pooled_effects',effects),('pooled_soft_local_transitions',transitions)]:
        pd.DataFrame(data).to_csv(H.ROOT/'results'/(name+'.tsv'),sep='\t',index=False)


def range_reports():
    counts=pd.concat([pd.read_csv(H.directory('range_predict',i)/'chromosome_counts.tsv',sep='\t') for i in range(1,85)],ignore_index=True)
    numeric=[c for c in counts if c not in ['set_id','classifier','chrom','mode']]
    d=counts.groupby(['set_id','classifier','mode'])[numeric].sum().reset_index()
    metadata=pd.DataFrame(H.read(checked(RANGE/'design/unit_sets.json'))).drop(columns='samples')
    d=d.merge(metadata,on='set_id',validate='many_to_one')
    d['soft_fraction']=d.soft/d.N;d['hard_fraction']=d.hard/d.N;d['soft_share_typed']=d.soft/(d.hard+d.soft)
    d.to_csv(H.ROOT/'results/range_set_counts.tsv',sep='\t',index=False)
    group=['design','unit','clade3','lineage','classifier','mode']
    means=d.groupby(group+['kind'])[['soft_fraction','hard_fraction','soft_share_typed']].mean().reset_index()
    units=means[means.kind=='unit'].merge(means[means.kind=='control'],on=group,suffixes=('_local','_mixed'),validate='one_to_one')
    old=pd.read_csv(checked(RANGE/'results/unit_vs_control_summary.tsv'),sep='\t')
    old=old[['design','unit','km_from_core']].drop_duplicates()
    units=units.merge(old,on=['design','unit'],validate='many_to_one')
    for stat in ['soft_fraction','hard_fraction','soft_share_typed']:units['mixed_minus_local_'+stat]=units[stat+'_mixed']-units[stat+'_local']
    units.to_csv(H.ROOT/'results/range_local_vs_mixed.tsv',sep='\t',index=False)
    correlations=[]
    for key,a in units.groupby(['design','clade3','classifier','mode']):
        for stat in ['soft_fraction_local','soft_share_typed_local','mixed_minus_local_soft_fraction','mixed_minus_local_soft_share_typed']:
            ok=a[[stat,'km_from_core']].dropna();rho=float(spearmanr(ok.km_from_core,ok[stat]).statistic) if len(ok)>=4 and ok[stat].nunique()>1 else np.nan
            correlations.append(dict(zip(['design','clade3','classifier','mode'],key),metric=stat,n=len(ok),rho=rho,
                interpretation='Descriptive;distance covaries with lineage;shared controls and population ranges are not independent colonizations'))
    H.table(H.ROOT/'results/range_distance_correlations.tsv',correlations)


def simulation_reports():
    source=H.B/'selection_scans/diploshic_structured_neutral_20261121/results/structured_all_truth_predictions.tsv'
    d=pd.read_csv(checked(source),sep='\t');rows=[]
    for subset,take in [('all500',np.ones(len(d),bool)),('library_heldout100',d.role=='library_heldout')]:
        own=d[take].copy()
        if own.empty:continue
        for (group,truth),a in own.groupby(['group','true_class']):
            p=a[['prob_'+c for c in CLASSES]].to_numpy()
            for mode in MODES:
                label=calls(p,mode)
                for prediction in ['hard','soft','ambiguous','not_detected','neutral','linkedHard','linkedSoft']:
                    rows.append(dict(group=group,truth=truth,source='selected_structured',subset=subset,mode=mode,prediction=prediction,
                        n=int((label==prediction).sum()),N=len(a),fraction=float((label==prediction).mean())))
    # The original five-class heldout panel is a separately labelled in-distribution comparison.
    models=H.read(H.ROOT/'design/models.json')
    for group,info in models.items():
        with np.load(checked(__import__('pathlib').Path(info['root'])/'results/evaluation1500/heldout_probabilities.npz')) as z:p=z['probability'];truth=CLASSES[z['truth']]
        for mode in MODES:
            label=calls(p,mode)
            for t in ['hard','soft','neutral']:
                y=label[truth==t]
                for prediction in ['hard','soft','ambiguous','not_detected','neutral','linkedHard','linkedSoft']:
                    rows.append(dict(group=group,truth=t,source='original_discoal',subset='model_selection300',mode=mode,prediction=prediction,
                        n=int((y==prediction).sum()),N=len(y),fraction=float((y==prediction).mean())))
    pd.DataFrame(rows).to_csv(H.ROOT/'results/structured_and_discoal_current_rule.tsv',sep='\t',index=False)


def run():
    H.verify();local_reports();range_reports();simulation_reports()
    from documentation import update
    update('complete')
    H.write(H.directory('compare',1)/'completion.json',dict(state='complete'))
