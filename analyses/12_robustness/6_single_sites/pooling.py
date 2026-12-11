"""Re-predict preserved local/mixed and range-wide empirical features."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import resource_helpers as H
from threshold_core import cnn_labels

OLD=H.B/'selection_scans/hardsoft_colonization_hypotheses_20261112'
RANGE=H.B/'selection_scans/population_sweeps_existing_classifiers_20261114'
INPUT=H.B/'selection_scans/diploshic_literature_priors_20261030/groups'
META=H.B/'iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv'
CLASSES=np.array(['hard','neutral','soft','linkedSoft','linkedHard'])


def checked(path):
    path=Path(path);expected=H.read(H.ROOT/'design/input_hashes.json')[str(path)]
    assert H.digest(path)==expected,('Changed source',path)
    return path


def network(group):
    native=H.module('original_frozen_CNN',H.B/'selection_scans/diploshic_sliding50kb_step10kb_20261121/software/analysis.py')
    return native.network(group)


def calls(p,mode='primary'):
    shape=p.shape[:-1];flat=p.reshape(-1,5)
    if mode=='legacy_argmax':answer=CLASSES[flat.argmax(1)]
    elif mode=='gate0.7_odds3':answer=cnn_labels(flat,3,3,((flat[:,0]+flat[:,2])>.7).astype(float))
    else:answer=cnn_labels(flat,10 if mode=='gate0.9_odds10' else 3,10 if mode=='gate0.9_odds10' else 3)
    return answer.reshape(shape)


def distance_matrix(frame):
    a=np.deg2rad(frame[['Lat','Long']].to_numpy(float));lat=a[:,0];lon=a[:,1]
    q=np.sin((lat[:,None]-lat)/2)**2+np.cos(lat[:,None])*np.cos(lat)*np.sin((lon[:,None]-lon)/2)**2
    return 12742*np.arcsin(np.sqrt(np.clip(q,0,1)))


def membership(group,kind,task):
    names=H.read(checked(INPUT/group/'design/group_profile.json'))['sample_names']
    meta=pd.read_csv(checked(META)).set_index('BAM').loc[names].copy()
    meta['PopID']=meta.PopID.astype(str);sc=meta.groupby('PopID')[['Lat','Long']].mean();ids=list(sc.index)
    par={i:i for i in ids}
    def root(i):
        while par[i]!=i:i=par[i]
        return i
    dm=distance_matrix(sc)
    for a,i in enumerate(ids):
        for b,j in enumerate(ids):
            if i<j and dm[a,b]<=10:par[root(i)]=root(j)
    site=np.array([root(pid) for pid in meta.PopID]);rng=np.random.default_rng(20261114+task);subsets={}
    if kind=='local_site':
        for unit in sorted(set(site)):
            idx=np.where(site==unit)[0];k=len(idx)
            if k<4:continue
            tag='+'.join(sorted(set(meta.PopID.iloc[idx])));subsets['site_'+tag]=idx
            for rep in range(10):subsets[f'random{k}_{tag}_{rep}']=np.sort(rng.choice(len(names),k,replace=False))
    else:
        pop=meta.new_pop.to_numpy();cnt=pd.Series(pop).value_counts()
        if group=='north_der_node968':
            big=list(cnt.index[cnt>=12])
            for p in big:subsets[f'local_{p}']=np.where(pop==p)[0]
            for rep in range(10):
                subsets[f'mix6+6_{rep}']=np.sort(np.concatenate([rng.choice(np.where(pop==p)[0],6,replace=False) for p in big[:2]]))
                subsets[f'random12_{rep}']=np.sort(rng.choice(len(names),12,replace=False))
        else:
            for p,k in cnt[cnt>=(4 if group=='coast_der_node1057' else 5)].items():
                k=int(k);subsets[f'local_{p}']=np.where(pop==p)[0]
                for rep in range(10):subsets[f'random{k}_{p}_{rep}']=np.sort(rng.choice(len(names),k,replace=False))
    geog=[];dist=distance_matrix(meta)
    for key,idx in subsets.items():
        dd=dist[np.ix_(idx,idx)];values=dd[np.triu_indices(len(idx),1)]
        geog.append(dict(group=group,design=kind,chrom=f'Chr_{task:02d}',subset=key,n=len(idx),
            source_PopIDs='+'.join(sorted(set(meta.PopID.iloc[idx]))),n_geographic_units=len(set(site[idx])),
            max_distance_km=float(np.nanmax(values)),mean_pair_distance_km=float(np.nanmean(values)),
            samples=';'.join(np.asarray(names)[idx])))
    return names,subsets,geog


def callable_matrix(obs,subsets,coords):
    with np.load(checked(obs)) as z:
        length=int(z['length']);pp=z['positions'];g=z['genotypes'];mask=np.unpackbits(z['mask_packed'])[:length].astype(bool)
        names=list(z['sample_names'])
    nbins=length//50000;exposure=mask[:nbins*50000].reshape(nbins,50000).sum(1)
    si=np.array([int(t['subwindow_index']) for t in coords]);rows=[]
    for idx in subsets.values():
        gt=g[:,idx];valid=((gt>=0)&(gt<=1)).all(2);n=2*valid.sum(1);ac=np.where(valid[:,:,None],gt,0).sum((1,2))
        bad=(valid.mean(1)<.5)|(ac==0)|(ac==n)
        positions=pp[bad&mask[pp]];bins=np.bincount(positions//50000,minlength=nbins+1)[:nbins]
        counts=exposure-bins
        rows.append(np.min(counts[si[:,None]+np.arange(11)],axis=1)/50000)
    return np.asarray(rows),names,(pp,g,mask)


def local(i):
    H.verify();case=H.read(H.ROOT/'design/local_cases.json')[i-1];group=case['group'];predict=network(case['classifier'])
    full=pd.read_csv(checked(H.B/'selection_scans/diploshic_sliding50kb_step10kb_20261121/results/window_predictions_all_groups.tsv.gz'),sep='\t')
    full=full[full.group==group].set_index(['chrom','target_start0']);out=H.directory('local',i);out.mkdir(parents=True,exist_ok=True)
    geography=[];parity=[];unavailable=[]
    feature=H.module('current_native_features',Path(H.read(H.ROOT/'design/models.json')[group]['feature_source']))
    for kind in ['local_site','local']:
        paths=sorted((OLD/'work'/kind).glob(group+'.Chr_*.npz'))
        if not paths:
            unavailable.append(dict(group=group,design=kind,reason='No cached feature files; separately audit whether any site meets4diploids'))
            continue
        assert len(paths)==14
        for task,p in enumerate(paths,1):
            chrom=f'Chr_{task:02d}';assert chrom in p.name
            with np.load(checked(p),allow_pickle=True) as z:
                keys=list(z['names']);x=z['feats'];sizes=z['sizes'];cc=z['coords'];targets=cc[:,1].astype(np.int64)
            names,subsets,gg=membership(group,kind,task)
            assert keys==list(subsets),(group,kind,chrom,'Source draw reconstruction')
            assert sizes.tolist()==[len(idx) for idx in subsets.values()]
            geography+=gg;coords=H.read(checked(INPUT/group/'features'/chrom/'coordinates.json'))
            assert targets.tolist()==[int(c['target_start0']) for c in coords]
            exposure,observed_names,obs=callable_matrix(OLD/'work/c5'/f'{group}.{chrom}.obs.npz',subsets,coords)
            assert names==observed_names
            # Independently rebuild the first real local vector on each chromosome.
            pp,g,mask=obs;idx=next(iter(subsets.values()));a=int(coords[0]['context_start0']);b=a+550000
            left,right=np.searchsorted(pp,[a,b]);actual=feature.vector(pp[left:right]-a,g[left:right][:,idx],mask[a:b])
            assert np.allclose(actual,x[0,0],rtol=1e-5,atol=1e-7,equal_nan=True),(group,kind,chrom,'Feature mismatch')
            parity.append(dict(group=group,design=kind,chrom=chrom,feature_parity=True))
            del obs,pp,g,mask
            probability=predict(x.reshape(-1,132)).reshape(len(keys),len(targets),5)
            with np.load(checked(INPUT/group/'features'/chrom/'features.npz')) as z:fullx=z['features']
            fullp=predict(fullx);f=full.loc[[(chrom,int(t)) for t in targets]]
            common=f.in_common_six_groups.to_numpy(bool)
            if case['classifier']==group:
                old=f[['prob_'+c for c in CLASSES]].to_numpy();delta=float(np.max(np.abs(old-fullp)))
                assert delta<2e-5,('Frozen full-group scores not reproduced',group,chrom,delta)
                parity[-1]['full_pool_probability_max_delta']=delta
            np.savez_compressed(out/f'{kind}_{chrom}.npz',names=np.array(keys),probability=probability,targets=targets,
                n=sizes,min_callable=exposure,common=common,full_probability=fullp)
            H.write(out/'progress.json',dict(design=kind,chrom=chrom,time=__import__('time').time()))
    pd.DataFrame(geography).to_csv(out/'geographic_sampling.tsv.gz',sep='\t',index=False)
    H.table(out/'parity.tsv',parity)
    H.write(out/'completion.json',dict(state='complete',case=case,unavailable=unavailable,no_new_features_except_parity_checks=True))


def range_predict(i):
    H.verify();case=H.read(H.ROOT/'design/range_cases.json')[i-1];group=case['classifier'];chrom=case['chrom'];predict=network(group)
    sets={s['set_id']:s for s in H.read(checked(RANGE/'design/unit_sets.json')) if s['clade3']==case['clade']}
    coords=H.read(checked(INPUT/group/'features'/chrom/'coordinates.json'));eligible={int(c['target_start0']) for c in coords}
    out=H.directory('range_predict',i);out.mkdir(parents=True,exist_ok=True);saved={};summaries=[]
    for p in sorted((RANGE/'work/feat').glob(chrom+'.c*.npz')):
        with np.load(checked(p)) as z:
            for key in z.files:
                if not key.endswith('__X') or key[:-3] not in sets:continue
                sid=key[:-3];targets=z[sid+'__T'];keep=np.array([int(t) in eligible for t in targets])
                probability=predict(z[key][keep]);saved[sid+'__p']=probability;saved[sid+'__T']=targets[keep]
                for mode in ['primary','legacy_argmax','gate0.7_odds3','gate0.9_odds10']:
                    labels=calls(probability,mode);n=len(labels)
                    summaries.append(dict(set_id=sid,classifier=group,chrom=chrom,mode=mode,N=n,
                        **{label:int((labels==label).sum()) for label in ['hard','soft','neutral','linkedHard','linkedSoft','ambiguous','not_detected']},
                        sum_prob_soft=float(probability[:,2].sum()),sum_prob_hard=float(probability[:,0].sum())))
    assert len(saved)==2*len(sets),(case,len(saved),len(sets))
    np.savez_compressed(out/'probabilities.npz',**saved);H.table(out/'chromosome_counts.tsv',summaries)
    H.write(out/'completion.json',dict(state='complete',case=case,sets=len(sets),native_preprocessing=True))
