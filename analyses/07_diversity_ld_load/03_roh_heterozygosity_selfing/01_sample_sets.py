"""define FULL / NO_G2PLUS / OUTCROSSED_ONLY sample sets
and sample-size-matched random draws from FULL (seed fixed)."""
import json, numpy as np, pandas as pd
from pathlib import Path
B=Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4');D=B/'selection_scans/selfing_sensitivity_diversity_roh_20261204'
c=pd.read_csv(B/'selection_scans/sample_crosstype_audit_20261203/results/six_group_sample_crosstype.tsv',sep='\t')
cls={'Crossed':'outcrossed','Field':'field','G1':'G1','G1-field':'G1'}
c['selfing_class']=c.cross_type.map(cls).fillna('G2+')
assert c.cross_type[c.selfing_class=='G2+'].isin(['G2','G3','G4','G5','G6','G7','Inbred','Selfed G2+ (old lab line)']).all()
c['in_FULL']=True; c['in_NO_G2PLUS']=c.selfing_class!='G2+'; c['in_OUTCROSSED_ONLY']=c.selfing_class.isin(['outcrossed','field'])
c[['BAM','group','code','cross_type','selfing_class','in_FULL','in_NO_G2PLUS','in_OUTCROSSED_ONLY']].to_csv(D/'results/sample_sets.tsv',sep='\t',index=False)
G=['coast_anc_node997','coast_der_node1057','north_anc_node672','north_der_node968','south_anc_node1145_noSCH','south_der_node1194']
counts=pd.DataFrame([{'group':g,**{s:int(c[(c.group==g)&c['in_'+s]].shape[0]) for s in ['FULL','NO_G2PLUS','OUTCROSSED_ONLY']}} for g in G])
counts.to_csv(D/'results/sample_set_counts.tsv',sep='\t',index=False);print(counts)
rng=np.random.default_rng(20261204);sets=[]
for g in G:
    full=sorted(c.BAM[c.group==g])
    for s in ['FULL','NO_G2PLUS','OUTCROSSED_ONLY']:
        mem=sorted(c.BAM[(c.group==g)&c['in_'+s]])
        if len(mem)>=2: sets.append(dict(id=f'{g}|{s}',group=g,set=s,kind='observed',n=len(mem),samples=mem))
        if s!='FULL' and 2<=len(mem)<len(full):
            for k in range(100):
                sets.append(dict(id=f'{g}|{s}|draw{k:03d}',group=g,set=s,kind='size_matched_draw',n=len(mem),draw=k,samples=sorted(rng.choice(full,len(mem),replace=False).tolist())))
json.dump(dict(seed=20261204,draws_per_subset=100,note='draws are random subsets of the FULL group with the subset n; only where 2<=n_subset<n_full',sets=sets),open(D/'design/sample_sets.json','w'),indent=1)
print(len(sets),'sets', sum(s['kind']=='observed' for s in sets),'observed')
