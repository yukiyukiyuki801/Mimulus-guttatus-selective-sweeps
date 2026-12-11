"""ROH (existing PLINK calls + subset-MAF reruns) and
individual heterozygosity, FULL vs NO_G2PLUS vs OUTCROSSED_ONLY, with size-matched draws."""
import json,sys,numpy as np,pandas as pd
from pathlib import Path
B=Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4');D=B/'selection_scans/selfing_sensitivity_diversity_roh_20261204'
CALL=146229047  # existing FROH denominator (24_roh_six_focal_clades.md)
ss=pd.read_csv(D/'results/sample_sets.tsv',sep='\t');SETS=json.load(open(D/'design/sample_sets.json'))['sets']
def per_ind(prefix,samples):
    rows=[]
    h={k:pd.read_csv(f'{prefix}.min{k}kb.hom',sep=r'\s+') for k in (100,300,500)}
    for s in samples:
        r={'BAM':s}
        x=h[100];x=x[x.IID==s];L=x.KB*1000
        r.update(n_roh=len(x),total_roh_mb=L.sum()/1e6,FROH=L.sum()/CALL,
                 n_short_100_300=int(((L>=1e5)&(L<3e5)).sum()),n_medium_300_500=int(((L>=3e5)&(L<5e5)).sum()),n_long_ge500=int((L>=5e5).sum()),
                 mb_short_100_300=L[(L<3e5)].sum()/1e6,mb_medium_300_500=L[(L>=3e5)&(L<5e5)].sum()/1e6,mb_long_ge500=L[L>=5e5].sum()/1e6)
        r['FROH_ge500kb']=r['mb_long_ge500']*1e6/CALL
        for k in (300,500):r[f'FROH_min{k}kb_run']=h[k][h[k].IID==s].KB.sum()*1000/CALL
        rows.append(r)
    return pd.DataFrame(rows)
METRICS=['FROH','total_roh_mb','n_roh','n_short_100_300','n_medium_300_500','n_long_ge500','mb_long_ge500','FROH_ge500kb']
out=[]
# existing calls (MAF on all 131)
ex=per_ind(B/'roh_six_focal_snpable_maf05_missing20/roh/six_focal.snpable.maf05.missing_lt20',ss.BAM)
old=pd.read_csv(B/'roh_six_focal_snpable_maf05_missing20/tables/six_focal_roh_per_individual.tsv',sep='\t')
chk=ex.merge(old[old.roh_min_kb==100][['BAM','n_roh','F_ROH','long_roh_mb_ge500kb']],on='BAM')
qa={'existing_reproduction_max_abs_FROH':float((chk.FROH-chk.F_ROH).abs().max()),'existing_reproduction_n_roh_equal':bool((chk.n_roh_x==chk.n_roh_y).all()),
    'existing_long_mb_max_abs':float((chk.mb_long_ge500-chk.long_roh_mb_ge500kb).abs().max())}
ex['callset']='existing_MAF_on_131'
inds=[ex]
for S in ['FULL','NO_G2PLUS','OUTCROSSED_ONLY']:
    p=D/f'roh_rerun/{S}/{S}'
    if Path(f'{p}.min500kb.hom').exists():
        smp=[l.strip() for l in open(D/f'roh_rerun/{S}.samples')]
        t=per_ind(p,smp);t['callset']=f'rerun_MAF_within_{S}';t['n_SNPs']=int(open(D/f'roh_rerun/{S}/n_sites.txt').read());inds.append(t)
ind=pd.concat(inds).merge(ss[['BAM','group','code','cross_type','selfing_class','in_NO_G2PLUS','in_OUTCROSSED_ONLY']],on='BAM')
# heterozygosity: existing Chr01 1-10Mb SNP-panel table + 25-kb all-sites per-callable-site het from this analysis (if available)
het=pd.read_csv(B/'selection_scans/sample_crosstype_audit_20261203/results/six_group_and_662_heterozygosity.tsv',sep='\t')[['BAM','heterozygosity']].rename(columns={'heterozygosity':'het_SNPpanel_chr01_10Mb'})
f=D/'results/sample_heterozygosity_allsites_25kb.tsv'
if f.exists():het=het.merge(pd.read_csv(f,sep='\t')[['BAM','het_per_called_site']],on='BAM',how='left')
ind=ind.merge(het,on='BAM',how='left')
ind.to_csv(D/'results/roh_het_per_individual.tsv',sep='\t',index=False)
HM=[c for c in ['het_SNPpanel_chr01_10Mb','het_per_called_site'] if c in ind]
# group x set summaries with size-matched null (draws from sample_sets.json)
rows=[]
for cs,t in ind.groupby('callset'):
    t=t.set_index('BAM')
    for s in SETS:
        if s['kind']=='observed' or True:
            mem=[x for x in s['samples'] if x in t.index]
            if len(mem)<len(s['samples']):continue
            r=dict(callset=cs,set_id=s['id'],group=s['group'],sample_set=s['set'],kind=s['kind'],n=s['n'])
            for m in METRICS+HM:r[m]=t.loc[mem,m].mean()
            rows.append(r)
summ=pd.DataFrame(rows)
obs=summ[summ.kind=='observed'].copy();dr=summ[summ.kind!='observed']
for m in METRICS+HM:
    g=dr.groupby(['callset','group','sample_set'])[m]
    nul=pd.DataFrame({f'{m}_null_mean':g.mean(),f'{m}_null_lo95':g.quantile(.025),f'{m}_null_hi95':g.quantile(.975)}).reset_index()
    obs=obs.merge(nul,on=['callset','group','sample_set'],how='left')
    p=[]
    for _,r in obs.iterrows():
        d=dr[(dr.callset==r.callset)&(dr.group==r.group)&(dr.sample_set==r.sample_set)][m]
        p.append(np.nan if len(d)==0 else float((d<=r[m]).mean()))
    obs[f'{m}_null_percentile']=p
obs.drop(columns='kind').to_csv(D/'results/roh_het_group_set_summary.tsv',sep='\t',index=False)
# per-individual by cross type within groups
ind[ind.callset=='existing_MAF_on_131'].groupby(['group','selfing_class'])[['FROH','n_roh','n_long_ge500','FROH_ge500kb']+HM].agg(['count','mean','median']).to_csv(D/'results/roh_het_by_crosstype.tsv',sep='\t')
json.dump(qa,open(D/'results/roh_QA.json','w'),indent=1);print(qa)
print(obs[obs.callset=='existing_MAF_on_131'][['group','sample_set','n','FROH','FROH_null_mean','FROH_null_lo95','FROH_null_hi95','n_long_ge500']+HM].to_string())
