"""Native re-scoring of saved histories and empirical phases, with checkpoints."""
from pathlib import Path
from functools import lru_cache
import json,os,time
import numpy as np
import pandas as pd
import resource_helpers as H
from inputs import group_input,donor_masks
from native import run,raw

@lru_cache(None)
def infos():return H.read(H.ROOT/'design/group_sources.json')
@lru_cache(None)
def donors(g):return H.read(infos()[g]['donors'])
@lru_cache(None)
def bound(g):
    i=list(infos()).index(g)+1
    return H.read(H.B/f'selection_scans/h12_structured_six_scales_20261121/runs/audit_{i:04d}/source_hashes.json')
@lru_cache(maxsize=14)
def ancestry(chrom):
    f=H.directory('prep',int(chrom[-2:]))/'masks.npz'
    with np.load(f) as z:return np.unpackbits(z['ancestry_called_packed'])[:int(z['length'])].astype(bool)

def load_case(c):
    g=c['group']
    if c['background']=='discoal_ideal':
        p=Path(c['payload'])
        if not p.exists():
            missing=H.read(H.B/'selection_scans/h123_g123_fixed500_20261121/design/unavailable_discoal_payloads.json')
            assert any(x['group']==g and x['cls']==c['truth'] and x['rep']==c['rep'] for x in missing),('Unexpected missing payload',p)
            return np.empty(0),np.empty((0,2*len(H.read(H.ROOT/'design/members.json')[g])),np.int8),dict(reason='historically_unavailable_packed_payload',callable_fraction=1.)
        with np.load(p) as z:
            pos=z['positions'];hp=np.unpackbits(z['haplotypes_packed'],axis=1)[:,:int(z['haploid_samples'])]
            assert str(z['group'])==g and str(z['truth'])==c['truth']
        return pos,hp,dict(callable_fraction=1.,Q=None,observation='true_haplotypes_ideal')
    info=infos()[g];fam=c['family'];folder=Path(info['library'])/f'runs/family_{fam["index"]:05d}'/c['truth']
    m=H.read(folder/'status.json');assert m['state']=='complete' and m['group']==g and m['cls'] in [c['truth'],c['truth']+'_100']
    rng=np.random.default_rng(fam['seed']+11);donor=donors(g)[int(rng.integers(len(donors(g))))]
    with np.load(donor['path']) as z:mask=np.unpackbits(z['callable_mask_packed'])[:550000].astype(bool)
    p=folder/'inferred_haplotypes.npz'
    if p.exists():
        assert H.digest(p)==bound(g)[str(p)],('Frozen inferred phase changed',p)
        with np.load(p) as z:pos=z['positions'];hp=z['haplotypes']
        if hp.shape[0]!=len(pos):hp=hp.T
    else:
        assert H.read(folder/'metrics.json').get('unscorable_reason')=='fewer_than_two_segregating_sites'
        pos=np.empty(0,int);hp=np.empty((0,2*info['sample_diploids']),np.int8)
    known=ancestry(donor['chrom'])[donor['start0']:donor['end0']]
    assert len(known)==550000
    keep=known[np.floor(pos).astype(int)];filtered=int((~keep).sum());pos,hp=pos[keep],hp[keep]
    return pos,hp,dict(callable_fraction=float(mask[250000:300000].mean()),
        callable_and_ancestry_fraction=float((mask&known)[250000:300000].mean()),
        donor_chrom=donor['chrom'],donor_start0=donor['start0'],Porch_missing_sites_removed=filtered,
        Q=info['Q'],selfing=info['selfing'],observation='saved_inferred_phase_plus_donor_Porch_availability')

def finish_case(c,folder,radius,threads=None):
    if (folder/'completion.json').exists() and (folder/'case.json').exists():return
    pos,hp,meta=load_case(c);ac=hp.sum(1);seg=(ac>0)&(ac<hp.shape[1]);pos,hp=pos[seg],hp[seg]
    H.write(folder/'case.json',dict(c,**meta))
    if meta['callable_fraction']<.3:
        H.write(folder/'completion.json',dict(state='complete',reason='target_callability_below30percent',scored_cores=0,seconds=0))
    else:run(folder,pos,hp,radius,threads=threads)

def sim(i):
    H.verify();batch=H.case(i);radius=H.read(H.ROOT/'design/selected_radius.json')['radius'];out=H.directory('sim',i)
    for c in batch['cases']:
        folder=out/'cases'/c['id'];folder.mkdir(parents=True,exist_ok=True);finish_case(c,folder,radius)
    H.write(out/'completion.json',dict(state='complete',group=batch['group'],background=batch['background'],
        attempted_histories=len(batch['cases']),all_histories_preserved=True,new_genetic_simulations=0))

def pilot(i):
    H.verify();g=H.read(H.ROOT/'design/contract.json')['groups'][i-1];out=H.directory('pilot',i)
    cases=H.read(H.ROOT/'design/simulation_cases.json');selected=[]
    for background in ['structured_observed','discoal_ideal']:
        for truth in ['NEUTRAL','HARD','SOFT']:
            own=[c for c in cases if c['group']==g and c['background']==background and c['truth']==truth]
            # Frozen identifiers, independent of native outcome and empirical type.
            selected+=sorted(own,key=lambda c:c['id'])[:2]
    rows=[]
    for c in selected:
        for radius in [200,400]:
            folder=out/f'w{radius}'/c['id'];folder.mkdir(parents=True,exist_ok=True)
            finish_case(c,folder,radius,threads=4);rows.append(dict(H.read(folder/'completion.json'),group=g,kind='simulation',case=c['id'],radius=radius))
    # Three pre-score SNP-density strata; broad-context vs550kb core parity.
    chrom='Chr_01';pos,hp=group_input(g,chrom)
    av=pd.read_csv(H.directory('prep',1)/'availability.tsv.gz',sep='\t');av=av[(av.group==g)&av.callable_eligible&av.full_context&(av.MAF_eligible_cores>0)]
    L=H.read(H.ROOT/'design/empirical_inputs.json')[chrom]['length']
    av=av[(av.start0>=750000)&(av.end0+750000<=L)].sort_values(['S','start0'])
    chosen=av.iloc[sorted(set(int((len(av)-1)*q) for q in [.1,.5,.9]))]
    radius=H.read(H.ROOT/'design/selected_radius.json')['radius'];parity=[]
    for r in chosen.itertuples():
        frames=[]
        for extension in [250000,750000]:
            a,b=np.searchsorted(pos,[r.start0-extension,r.end0+extension]);origin=r.start0-extension
            folder=out/f'actual_{r.start0}_{extension}';run(folder,pos[a:b]-origin,hp[a:b],radius,
                start=extension,end=extension+50000,threads=4,ids=np.arange(a,b))
            d=raw(folder);frames.append(d)
            rows.append(dict(H.read(folder/'completion.json'),group=g,kind='empirical',case=f'{chrom}:{r.start0}:{extension}',radius=radius))
        narrow,broad=frames
        left,right=np.searchsorted(pos,[r.start0-250000,r.end0+250000])
        ids=broad['#locusID'].str[1:].astype(int) if len(broad) else pd.Series([],dtype=int)
        broad=broad[(ids-left>=radius)&(right-1-ids>=radius)].copy()
        common=sorted(set(narrow['#locusID'])&set(broad['#locusID']))
        a=narrow.set_index('#locusID').loc[common];b=broad.set_index('#locusID').loc[common]
        same=set(narrow['#locusID'])==set(broad['#locusID'])
        numeric=all(np.allclose(a[k],b[k],rtol=1e-6,atol=1e-6,equal_nan=True) for k in ['iHH1','iHH0','iHHL1','iHHL0','uiHS','uRiHS1','uRiHS0','uiHSL'])
        parity.append(dict(group=g,chrom=chrom,start0=r.start0,radius=radius,narrow_cores=len(narrow),
            broad_matched_flank_cores=len(broad),shared_cores=len(common),core_set_parity=bool(same),numerical_parity=bool(numeric)))
    H.table(out/'benchmarks.tsv',rows);H.table(out/'context_parity.tsv',parity)
    H.write(out/'completion.json',dict(state='complete',group=g,simulation_cases=len(selected)*2,actual_windows=len(chosen),
        full_context_score_parity=all(r['core_set_parity'] and r['numerical_parity'] for r in parity)))

def empirical(i):
    H.verify();case=H.read(H.ROOT/'design/empirical_cases.json')[i-1];g=case['group'];chrom=case['chrom'];out=H.directory('empirical',i)
    mode=H.read(H.ROOT/'design/empirical_mode.json')['mode'];radius=H.read(H.ROOT/'design/selected_radius.json')['radius']
    pos,hp=group_input(g,chrom);av=pd.read_csv(H.directory('prep',int(chrom[-2:]))/'availability.tsv.gz',sep='\t');av=av[av.group==g]
    if mode=='whole_chromosome':
        L=H.read(H.ROOT/'design/empirical_inputs.json')[chrom]['length']
        result=run(out/'whole',pos,hp,radius,start=0,end=L)
        H.write(out/'completion.json',dict(state='complete',case=case,mode=mode,**{k:v for k,v in result.items() if k!='state'}));return
    for r in av.itertuples():
        folder=out/f'target_{r.start0}';folder.mkdir(parents=True,exist_ok=True)
        if (folder/'completion.json').exists():continue
        if not r.callable_eligible or not r.full_context:
            H.write(folder/'completion.json',dict(state='complete',scored_cores=0,reason='callability_or_context_ineligible'));continue
        a,b=np.searchsorted(pos,[r.start0-250000,r.end0+250000]);run(folder,pos[a:b]-(r.start0-250000),hp[a:b],radius)
    H.write(out/'completion.json',dict(state='complete',case=case,mode=mode,targets=len(av)))
