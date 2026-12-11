"""genome-wide pi, thetaW, Tajima's D per group x sample set,
FULL reproduction check against the existing 25-kb run, and size-matched null draws."""
import json,glob,numpy as np,pandas as pd,sys
from pathlib import Path
sys.path.insert(0,'/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/window_stats_25kb_callable30_20261108/software/pixy_2.2.4')
import pixy.calc as calc
B=Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4');D=B/'selection_scans/selfing_sensitivity_diversity_roh_20261204'
SETS=json.load(open(D/'design/sample_sets.json'))['sets'];ORD=json.load(open(D/'design/component_order.json'))['set_ids']
setinfo={s['id']:s for s in SETS};ORDER=json.load(open(D/'design/component_sample_order.json'))
# observed native window tables
obs=pd.concat([pd.read_csv(f,sep='\t') for f in sorted(glob.glob(str(D/'runs/chrom_*/group_stats_25kb.tsv.gz')))])
assert obs.chrom.nunique()==14,obs.chrom.unique()
# FULL reproduction vs existing 25-kb run
old=pd.read_csv(B/'selection_scans/window_stats_25kb_callable30_20261108/results/group_stats_25kb.tsv.gz',sep='\t')
f=obs[obs.sample_set=='FULL'].merge(old,on=['chrom','start0','group'],suffixes=('','_old'))
qa={'FULL_windows_compared':int(len(f)),'existing_windows':int(len(old))}
for c in ['pi','theta_w','tajimas_d','observed_sites','segregating_sites','pi_count_diffs','pi_count_comparisons']:
    a,b=f[c],f[c+'_old'];qa[f'max_abs_diff_{c}']=float(np.nanmax(np.abs(a-b))) ;qa[f'NA_pattern_equal_{c}']=bool((a.isna()==b.isna()).all())
# primary windows per group = existing pass_primary for that group (full-width, mask>=30%, observed>0 in FULL)
prim=old[old.pass_primary.astype(str)=='True'][['chrom','start0','group']]
prim_keys={g:set(zip(t.chrom,t.start0)) for g,t in prim.groupby('group')}
# components
comp=[];samp={}
for fz in sorted(glob.glob(str(D/'runs/Chr_*/components_*.npz'))):
    chrom=Path(fz).parent.name;start=int(Path(fz).stem.split('_')[1]);z=np.load(fz)
    comp.append((chrom,start,z['sets']));samp[(chrom,start)]=z['sample_het_called']
gid=np.array([setinfo[i]['group'] for i in ORD])
tot=np.zeros((len(ORD),7));dsum=np.zeros(len(ORD));dn=np.zeros(len(ORD));dlist=[]
for chrom,start,V in comp:
    mask=np.array([(chrom,start) in prim_keys[g] for g in gid])
    if not mask.any():continue
    tot[mask]+=V[mask]
    # window Tajima's D from components with native pixy stdev
    for j in np.where(mask)[0]:
        d,c,th,ns,rp,nsum,mut=V[j]
        sd=calc.calc_tajima_d_stdev(int(nsum),int(ns),int(mut))
        if sd>0 and np.isfinite(sd):dsum[j]+=(rp-th)/sd;dn[j]+=1
qa['component_windows']=len(comp)
res=pd.DataFrame({'set_id':ORD,'group':gid,'sample_set':[setinfo[i]['set'] for i in ORD],'kind':[setinfo[i]['kind'] for i in ORD],'n':[setinfo[i]['n'] for i in ORD],
    'pi':tot[:,0]/tot[:,1],'theta_w':tot[:,2]/tot[:,3],'tajimas_d_mean_window':dsum/dn,'windows_D':dn,'observed_sites':tot[:,3],'segregating_mutations':tot[:,6]})
res.to_csv(D/'results/diversity_all_sets_incl_draws.tsv',sep='\t',index=False)
# check genome-wide FULL equals native-window aggregation of observed table
o2=obs.merge(prim,on=['chrom','start0','group'])
gw=o2.groupby(['group','sample_set']).apply(lambda t:pd.Series(dict(pi_native=t.pi_count_diffs.sum()/t.pi_count_comparisons.sum(),
    theta_native=t.theta_w_raw.sum()/t.theta_w_observed_sites.sum(),D_native=t.tajimas_d.mean()))).reset_index()
og=old.merge(prim,on=['chrom','start0','group']).groupby('group').apply(lambda t:pd.Series(dict(pi_existing=t.pi_count_diffs.sum()/t.pi_count_comparisons.sum(),
    theta_existing=t.theta_w_raw.sum()/t.theta_w_observed_sites.sum(),D_existing=t.tajimas_d.mean(),pi_existing_mean_window=t.pi.mean()))).reset_index()
o=res[res.kind=='observed'].merge(gw,on=['group','sample_set']).merge(og,on='group')
qa['genomewide_vectorized_vs_native_pi_maxrel']=float(((o.pi-o.pi_native)/o.pi_native).abs().max())
qa['genomewide_vectorized_vs_native_D_maxabs']=float((o.tajimas_d_mean_window-o.D_native).abs().max())
F=o[o.sample_set=='FULL'];qa['FULL_vs_existing_pi_maxrel']=float(((F.pi-F.pi_existing)/F.pi_existing).abs().max());qa['FULL_vs_existing_D_maxabs']=float((F.tajimas_d_mean_window-F.D_existing).abs().max())
dr=res[res.kind!='observed']
for m in ['pi','theta_w','tajimas_d_mean_window']:
    g=dr.groupby(['group','sample_set'])[m]
    o=o.merge(pd.DataFrame({f'{m}_null_mean':g.mean(),f'{m}_null_lo95':g.quantile(.025),f'{m}_null_hi95':g.quantile(.975)}).reset_index(),on=['group','sample_set'],how='left')
    o[f'{m}_null_percentile']=[np.nan if r.sample_set=='FULL' or not len(dr[(dr.group==r.group)&(dr.sample_set==r.sample_set)]) else float((dr[(dr.group==r.group)&(dr.sample_set==r.sample_set)][m]<=r[m]).mean()) for _,r in o.iterrows()]
    full=o[o.sample_set=='FULL'].set_index('group')[m];o[f'{m}_ratio_to_FULL']=o[m]/o.group.map(full)
o.to_csv(D/'results/diversity_group_set_summary.tsv',sep='\t',index=False)
# per-sample het per called site over the group's primary windows
rows=[]
for k,s in enumerate(ORDER):pass
grp=dict(pd.read_csv(D/'results/sample_sets.tsv',sep='\t')[['BAM','group']].values)
acc={s:np.zeros(2) for s in ORDER}
for key,a in samp.items():
    for k,s in enumerate(ORDER):
        if key in prim_keys[grp[s]]:acc[s]+=a[k]
pd.DataFrame([dict(BAM=s,het_calls=int(v[0]),called_sites=int(v[1]),het_per_called_site=v[0]/v[1]) for s,v in acc.items()]).to_csv(D/'results/sample_heterozygosity_allsites_25kb.tsv',sep='\t',index=False)
json.dump(qa,open(D/'results/diversity_QA.json','w'),indent=1);print(json.dumps(qa,indent=1))
print(o[['group','sample_set','n','pi','pi_null_lo95','pi_null_hi95','theta_w','tajimas_d_mean_window','tajimas_d_mean_window_null_lo95','tajimas_d_mean_window_null_hi95']].to_string())
