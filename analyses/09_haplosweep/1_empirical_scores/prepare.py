"""Freeze existing complete-sweep histories, roles and radii before prediction."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
import resource_helpers as H

def make_cases():
    groups=list(H.read(H.ROOT/'design/members.json'));allcases=[];batches=[]
    info=H.read(H.ROOT/'design/group_sources.json')
    for g in groups:
        rr=[]
        for fam in info[g]['families']:
            for truth in ['NEUTRAL','HARD','SOFT']:
                c=dict(id=f'S__{g}__{fam["index"]}__{truth}',group=g,background='structured_observed',truth=truth,
                    role='reference' if fam['role']=='library_train' else 'heldout',rep=fam['index'],family=fam)
                rr.append(c);allcases.append(c)
        for start in range(0,len(rr),60):batches.append(dict(id=len(batches)+1,group=g,background='structured_observed',cases=rr[start:start+60]))
    source=H.read(H.B/'selection_scans/h123_g123_fixed500_20261121/design/discoal_cases.json');lookup={}
    for c in source:
        for s in c['sources']:
            for rep in range(s['first'],s['first']+s['count']):lookup[c['group'],s['cls'],rep]=s['directory']
    for g in groups:
        available=sorted({k[2] for k in lookup if k[0]==g})
        key=lambda r:hashlib.sha256(f'20261122:{g}:{r}'.encode()).hexdigest()
        chosen=sorted(sorted([r for r in available if r%2==0],key=key)[:400]+sorted([r for r in available if r%2==1],key=key)[:100])
        assert len(chosen)==500
        rr=[]
        for rep in chosen:
            for truth in ['NEUTRAL','HARD','SOFT']:
                c=dict(id=f'D__{g}__{rep}__{truth}',group=g,background='discoal_ideal',truth=truth,
                    role='reference' if rep%2==0 else 'heldout',rep=rep,
                    payload=str(Path(lookup[g,truth,rep])/'packed_contexts'/f'rep_{rep:05d}.npz'))
                rr.append(c);allcases.append(c)
        for start in range(0,len(rr),60):batches.append(dict(id=len(batches)+1,group=g,background='discoal_ideal',cases=rr[start:start+60]))
    H.write(H.ROOT/'design/simulation_cases.json',allcases);H.write(H.ROOT/'design/cases.json',batches)
    H.write(H.ROOT/'design/empirical_cases.json',[dict(id=j+1,group=g,chrom=f'Chr_{i:02d}') for j,(g,i) in enumerate((g,i) for g in groups for i in range(1,15))])
    H.write(H.ROOT/'design/contract.json',dict(groups=groups,radii_availability=[100,200,400],
        radius_choice='Largest shared radius with>=98%window retention relative to100per side in EVERYgroup;also report absolute denominators',
        target_bp=50000,context_bp=550000,extension_bp_each_side=250000,window_step_bp=50000,
        no_genetic_or_phasing_simulations=True,primary_background='structured_observed',control='discoal_ideal',
        structured_roles='All400reference+100heldoutfamilies/truth/group',discoal_roles='Frozenhash-selected400reference+100heldoutreplicates/truth/group',
        minimum_callability=.3,ancestry_mask='Porchhomozygous base availability;per-group polymorphic compatibleSNVs',
        native_small_n_cluster_fraction=.2,native_MAF=.05,decay=.05,gap_scale=20000,max_gap=200000,
        normalization='REFERENCE NEUTRAL core rows only;native moving freq width.01;finite raw values;sampleSDddof1;freeze for all other roles',
        representative='Largest absolute normalized iHSL in central50kb,retaining undefined RiHS at that peak',
        detection='Reference-neutral central-window maximumq95/q99;pointwise per-window,not genomeFDR',
        typing='Three-model200nearestreferenceWINDOWrepresentatives in(abs_iHSL,selected_RiHS),Euclidean;tiesambiguous;not posterior',
        support_tiers=[.5,.7,.9],all_attempts_in_recovery_denominator=True,
        paper_adaptation='Complete sweeps evaluated through linked polymorphic cores;infinite-sites discoal fractional positions preserved ingeneticmap,integerphysicalprojection recorded;existingpolarizationmaskappliedtoSLiMdonorcoordinates',
        incomplete_sweeps='Not started;consider only after complete-sweep performance reviewed',
        public_and_priority_authorized=True,no_array_concurrency_cap=True))

def select_radius(i):
    H.verify();out=H.directory('select',i);out.mkdir(parents=True,exist_ok=True)
    data=pd.concat([pd.read_csv(H.directory('prep',j)/'availability.tsv.gz',sep='\t') for j in range(1,15)],ignore_index=True)
    data.to_csv(H.ROOT/'results/target_flank_availability.tsv.gz',sep='\t',index=False)
    rows=[];retentions={100:[],200:[],400:[]}
    for group,z in data.groupby('group'):
        base=z[z.callable_eligible&z.full_context];hascore=base.MAF_eligible_cores>0
        minimal=int((base.cores_w100>0).sum())
        for r in [100,200,400]:
            n=int((base[f'cores_w{r}']>0).sum());ratio=n/minimal if minimal else 0.;retentions[r].append(ratio)
            rows.append(dict(group=group,radius=r,all_targets=len(z),callable_targets=int(z.callable_eligible.sum()),
                full_context_callable_targets=len(base),targets_with_MAF_core=int(hascore.sum()),targets_with_flanking_core=n,
                fraction_of_all_targets=n/len(z),fraction_of_callable_context_targets=n/len(base) if len(base) else 0.,
                retention_relative_to_w100=ratio,flank_failed_cores=int((base.MAF_eligible_cores-base[f'cores_w{r}']).sum())))
    chosen=next(r for r in [400,200,100] if min(retentions[r])>=.98)
    H.table(H.ROOT/'results/flank_retention_summary.tsv',rows)
    H.write(H.ROOT/'design/selected_radius.json',dict(radius=chosen,criterion='>=98%retention versus100ineverygroup',
        chosen_without_type_labels_or_empirical_sweep_ratios=True,minimum_relative_retention=min(retentions[chosen])))
    H.write(out/'completion.json',dict(state='complete',radius=chosen))
