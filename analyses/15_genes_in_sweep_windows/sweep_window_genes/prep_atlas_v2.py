"""data for the candidate atlas, version 2 (user requests: allele frequency and EHH only for
the focal pair / focal group; zoomed gene panel of the 50-kb window; narrow statistic tracks).
Pages = union of (a) all current sweep windows with >= 3 independent signals (differentiation FST/PBS, XP-EHH, GEA, CLR, HaploSweep,
each in its top 5%; results/sweep_windows_signal_summary.tsv) and (b) the 18 hand-picked function-led candidates.
Per page:
- core SNP: same rule as prepare.py of climate_candidate_haplotype_tables_20261111 (matched pair-only phases, >= 80% called diploids in
  both groups, >= 2 copies of each state in the focal group, maximize focal-minus-sister frequency difference); restricted to the picked
  gene's body when a gene is picked, otherwise the 50-kb window. Representative tag, not a causal claim.
- frequency of the focal-enriched base in the focal and sister group (original called genotypes).
- EHH of both core alleles in the focal group (to 300 kb each side, physical distance).
- region = window +/- 250 kb (the 550-kb diPloSHIC context): diPloSHIC P(hard)+P(soft) (50-kb targets, focal and sister), FST (own
  pair), PBS (focal branch), pi (focal and sister), Tajima's D (focal), XP-EHH (SNPs; sign set so positive = longer haplotypes in the
  focal group), SweepFinder2 CLR (original 2-kb grid, focal), with each statistic's genome-wide 95th (5th for pi / Tajima's D)
  percentile in the focal group as a reference line.
- genes overlapping the 50-kb window (all, with Arabidopsis best-hit function)."""
import json,glob,csv,gzip,math,collections,numpy as np
from pathlib import Path
S=Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans');R=S/'candidate_genes_current_rules_20261205';O=R/'data_v2';O.mkdir(exist_ok=True)
PAIRS={'north':S/'relate_north_current_windows_20261107','coast':S/'relate_coast_south_extension_20261110/coast','south':S/'relate_coast_south_extension_20261110/south'}
GROUPS={'north':('North anc','North der'),'south':('South anc','South der'),'coast':('Coast anc','Coast der')}
GID={'North anc':'north_anc_node672','North der':'north_der_node968','South anc':'south_anc_node1145_noSCH','South der':'south_der_node1194','Coast anc':'coast_anc_node997','Coast der':'coast_der_node1057'}
HID={v:k for k,v in GID.items()}
TRIO={'north':'north_der_vs_anc_ref_southanc','south':'south_der_vs_anc_ref_northanc','coast':'coast_der_vs_anc_ref_northanc'}
fl=lambda x:(float(x) if x not in ('','NA','nan','None') and math.isfinite(float(x)) else None)
PICK=[('North der','Migut.02G169200','SLD1-like desaturase'),('North anc','Migut.02G022600','CIB1-like bHLH'),('North anc','Migut.02G022900','CCR2-like RNA-binding'),
   ('North anc','Migut.12G115600','FSD3-like Fe SOD'),('North anc','Migut.09G034800','WRKY72-like'),('North anc','Migut.03G059900','KCS4-like'),
   ('South der','Migut.04G114600','4CL2-like'),('South der','Migut.02G145500','GATA2-like'),('South der','Migut.14G234000','FAR (male sterility)-like'),
   ('South der','Migut.10G068400','CMO-like'),('South anc','Migut.03G085900','VIT-like'),('Coast der','Migut.04G035100','BI-1-like'),
   ('Coast der','Migut.06G023300','RCAR3-like'),('Coast der','Migut.02G059900','KUP7-like'),('Coast der','Migut.13G088200','CorA Mg transporter-like'),
   ('Coast anc','Migut.10G074000','CAS1-like'),('South der','Migut.14G212600','GSL12-like'),('North anc','Migut.13G024400','HXXXD acyltransferase')]
cand=list(csv.DictReader(open(R/'results/candidate_genes_current_windows.tsv'),delimiter='\t'))
bykey={(r['group'],r['gene_id']):r for r in cand}
pages={}
for g,gene,label in PICK:
    r=bykey[(g,gene)];pages[(g,r['chrom'],int(r['window_start0']))]=dict(gene=gene,label=label,picked=True)
for r in csv.DictReader(open(R/'results/sweep_windows_signal_summary.tsv'),delimiter='\t'):
    if int(r['n_independent_signals'])>=3:pages.setdefault((r['group'],r['chrom'],int(r['window_start0'])),dict(gene=None,label=None,picked=False))
win={(r['group'],r['chrom'],int(r['window_start0'])):r for r in csv.DictReader(open(R/'results/sweep_windows_signal_summary.tsv'),delimiter='\t')}
ann={r['gene_id']:r for r in csv.DictReader(open(S/'sweep_gene_functional_annotation_20261111/results/genome_gene_annotations.tsv'),delimiter='\t')}
genes_by_chr=collections.defaultdict(list)
for a in ann.values():genes_by_chr[a['chrom']].append(a)
need=collections.defaultdict(list)   # chrom -> list of (a,b)
for (g,c,s) in pages:need[c].append((s-250000,s+300000))
inreg=lambda c,x:any(a<=x<b for a,b in need[c])
# statistics in regions + genome-wide reference percentiles per group
T=collections.defaultdict(list);ref={}
def addref(key,vals,q):ref[key]=float(np.quantile(vals,q))
gs=collections.defaultdict(lambda:collections.defaultdict(list))
for r in csv.DictReader(gzip.open(S/'window_stats_25kb_callable30_20261108/results/group_stats_25kb.tsv.gz','rt'),delimiter='\t'):
    if r['pass_primary']!='True' or r['group'] not in HID:continue
    g=HID[r['group']];pi,td=fl(r['pi']),fl(r['tajimas_d'])
    if pi is not None:gs[g]['pi'].append(pi)
    if td is not None:gs[g]['tajimas_d'].append(td)
    if inreg(r['chrom'],int(r['start0'])):T[(r['chrom'])].append(dict(group=g,stat='pi',start=int(r['start0']),end=int(r['end0']),value=pi));T[r['chrom']].append(dict(group=g,stat='tajimas_d',start=int(r['start0']),end=int(r['end0']),value=td))
for g in gs:addref((g,'pi'),gs[g]['pi'],.05);addref((g,'tajimas_d'),gs[g]['tajimas_d'],.05)
fs=collections.defaultdict(list)
for r in csv.DictReader(gzip.open(S/'window_stats_25kb_callable30_20261108/results/pair_stats_25kb.tsv.gz','rt'),delimiter='\t'):
    if r['pass_primary']!='True' or r['group1'] not in HID or r['group2'] not in HID:continue
    a,b=HID[r['group1']],HID[r['group2']]
    if a.split()[0]!=b.split()[0]:continue
    v=fl(r['fst']);p=a.split()[0].lower()
    if v is None:continue
    fs[p].append(v)
    if inreg(r['chrom'],int(r['start0'])):T[r['chrom']].append(dict(group=p,stat='FST',start=int(r['start0']),end=int(r['end0']),value=v))
for p in fs:
    for g in GROUPS[p]:addref((g,'FST'),fs[p],.95)
ps=collections.defaultdict(list)
for r in csv.DictReader(gzip.open(S/'pbs_moments_joint_trios_20261119/inputs/empirical_pbs.tsv.gz','rt'),delimiter='\t'):
    if r['pass_primary']!='True':continue
    for p,t in TRIO.items():
        if r['pbs_id']!=t:continue
        for role,g in (('focal',GROUPS[p][1]),('comparison',GROUPS[p][0])):
            v=fl(r['pbs_'+role])
            if v is None:continue
            ps[g].append(v)
            if inreg(r['chrom'],int(r['start0'])):T[r['chrom']].append(dict(group=g,stat='PBS',start=int(r['start0']),end=int(r['end0']),value=v))
for g in ps:addref((g,'PBS'),ps[g],.95)
cl=collections.defaultdict(list)
for r in csv.DictReader(open(S/'sweepfinder2_six_groups_20261026/results/calibrated_position_scores.tsv'),delimiter='\t'):
    g=HID.get(r['group_id']);v=fl(r['CLR'])
    if g is None or v is None:continue
    cl[g].append(v);p=int(r['position1'])
    if inreg(r['chrom'],p):T[r['chrom']].append(dict(group=g,stat='CLR',start=p-1000,end=p+1000,value=v))
for g in cl:addref((g,'CLR'),np.unique(cl[g]),.95)
xp=collections.defaultdict(list)
for p in PAIRS:
    vals=[]
    for r in csv.DictReader(gzip.open(S/f'sweep_window_stat_enrichment_20261205/results/xpehh_{p}.tsv.gz','rt'),delimiter='\t'):
        v=fl(r['XPEHH'])
        if v is None:continue
        vals.append(v);c=r['CHR'];x=int(float(r['POSITION']))
        if inreg(c,x):T[c].append(dict(group=p,stat='XPEHH',start=x,end=x+1,value=v))
    vals=np.array(vals);ref[(GROUPS[p][1],'XPEHH')]=float(np.quantile(vals,.95));ref[(GROUPS[p][0],'XPEHH')]=float(np.quantile(-vals,.95))
h6=list(csv.DictReader(open(S/'hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv'),delimiter='\t'))
for r in h6:
    if inreg(r['chrom'],int(r['start0'])):T[r['chrom']].append(dict(group=HID[r['group']],stat='diPloSHIC',start=int(r['start0']),end=int(r['end0']),value=float(r['central_sweep_score']),keep=r['keep_primary']))
def load(pair,chrom,a,b):
    parts=[]
    for blk in range(max(0,a)//1000000,(b-1)//1000000+1):
        f=PAIRS[pair]/'inputs'/chrom/f'block_{blk:03d}.npz'
        if f.exists():
            with np.load(f) as z:parts.append({k:z[k] for k in z.files})
    d={k:np.concatenate([p[k] for p in parts]) for k in parts[0]};k=(d['positions']>=a)&(d['positions']<b);return {x:v[k] for x,v in d.items()}
def ehh(h,pos,core,tips):
    out=[]
    for allele in (0,1):
        t=np.array([j for j in tips if h[core,j]==allele]);n=len(t)
        if n<2:continue
        out.append((allele,0,1.0,n))
        for idx in (np.arange(core-1,-1,-1),np.arange(core+1,len(pos))):
            lab=np.zeros(n,np.int64)
            for i in idx:
                if abs(pos[i]-pos[core])>300000:break
                _,lab,cnt=np.unique(lab*2+h[i,t],return_inverse=True,return_counts=True);v=float(np.sum(cnt*(cnt-1))/(n*(n-1)))
                out.append((allele,int(pos[i]-pos[core]),v,n))
                if v==0:break
    return out
meta=[]
for pid,((g,c,s),info) in enumerate(sorted(pages.items(),key=lambda x:(not x[1]['picked'],x[0])),1):
    pair=g.split()[0].lower();fi=GROUPS[pair].index(g);sis=GROUPS[pair][1-fi]
    na=len(json.loads((PAIRS[pair]/'design/contract.json').read_text())['groups']['anc'])
    d=load(pair,c,s-350000,s+400000);pos=d['positions'];h=d['haplotypes'];nA,nD=d['called_anc'],d['called_der'];fA,fD=d['freq_anc'],d['freq_der']
    nhA=2*na;nhD=h.shape[1]-nhA;ff,fsis=(fA,fD) if fi==0 else (fD,fA);nf=nA if fi==0 else nD
    diff=ff-fsis;good=(nA>=.8*nhA)&(nD>=.8*nhD)&(np.abs(diff)>0);minor=np.minimum(ff*nf,(1-ff)*nf);bal=minor>=2-1e-8
    if info['gene']:a=ann[info['gene']];lo,hi=int(a['gene_start0']),int(a['gene_end0'])
    else:lo,hi=s,s+50000
    inr=(pos>=lo)&(pos<hi);inw=(pos>=s)&(pos<s+50000)
    tier=np.where(inr&good&bal,0,np.where(inr&good,1,np.where(inw&good&bal,2,np.where(inw&good,3,99))))
    idx=list(np.flatnonzero(tier<99));centre=(lo+hi)/2
    idx.sort(key=lambda i:(int(tier[i]),-abs(diff[i]),-min(nA[i]/nhA,nD[i]/nhD),-minor[i],abs(pos[i]-centre)))
    core=idx[0];state=1 if diff[core]>0 else 0
    base=(d['REF'][core] if d['flip'][core] else d['ALT'][core]) if state==1 else (d['ALT'][core] if d['flip'][core] else d['REF'][core])
    z=np.load(PAIRS[pair]/'inputs'/c/'original.npz');k=np.searchsorted(z['positions'],pos[core]);assert z['positions'][k]==pos[core]
    freqs=[]
    for gi,sl in enumerate((slice(0,na),slice(na,None))):
        gg=z['genotypes'][k,sl,:];valid=(gg>=0).all(1);alt=gg[valid].sum();n=2*valid.sum();fa=alt/n
        freqs.append(dict(group=GROUPS[pair][gi],freq=fa if base==d['ALT'][core] else 1-fa,called_diploids=int(valid.sum())))
    tips=range(0,nhA) if fi==0 else range(nhA,h.shape[1])
    E=[dict(allele='focal-enriched' if al==state else 'other',distance_bp=dd,EHH=v,n_haplotypes=n) for al,dd,v,n in ehh(h,pos,core,list(tips))]
    tr=[]
    for x in T[c]:
        if not (s-250000<=x['start']<s+300000):continue
        st=x['stat']
        if st in ('FST','XPEHH'):
            if x['group']!=pair:continue
            v=x['value'] if (st=='FST' or fi==1) else -x['value']   # XP-EHH positive = longer haplotypes in the focal group
            tr.append(dict(stat=st,series=g,start=x['start'],end=x['end'],value=v))
        elif st in ('pi','diPloSHIC'):
            if x['group'] in (g,sis):tr.append(dict(stat=st,series=x['group'],start=x['start'],end=x['end'],value=x['value']))
        elif x['group']==g:tr.append(dict(stat=st,series=g,start=x['start'],end=x['end'],value=x['value']))
    refs=[dict(stat=st,value=ref.get((g,st))) for st in ('FST','PBS','pi','tajimas_d','XPEHH','CLR')]+[dict(stat='diPloSHIC',value=0.9)]
    GN=[]
    for a in genes_by_chr[c]:
        if int(a['gene_end0'])>s and int(a['gene_start0'])<s+50000:
            GN.append(dict(gene_id=a['gene_id'],start=int(a['gene_start0']),end=int(a['gene_end0']),strand=a['strand'],function=(a['Arabidopsis_function'] or a['native_function'] or '')[:60],
                           focal=a['gene_id']==info['gene']))
    w=win[(g,c,s)]
    m=dict(page=pid,group=g,sister=sis,chrom=c,window_start0=s,picked=info['picked'],gene_id=info['gene'] or '',label=info['label'] or w['named_functions'].split(';')[0][:40],
           type=w['type'],score=w['score'],signals=w['signals'],n_signals=w['n_independent_signals'],shared_with=w['sweep_in_groups'],core_position1=int(pos[core])+1,
           core_in_gene=bool(inr[core]) if info['gene'] else '',core_tier=int(tier[core]),enriched_base=str(base),freq_diff=round(float(abs(diff[core])),3))
    meta.append(m)
    for name,data in (('freq',freqs),('ehh',E),('tracks',tr),('refs',refs),('genes',GN)):
        if not data:data=[dict(empty=1)]
        with open(O/f'p{pid:02d}_{name}.tsv','w') as f:
            ww=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in data for k in r)),delimiter='\t',lineterminator='\n');ww.writeheader();ww.writerows(data)
    print(pid,g,c,s,m['label'],flush=True)
with open(O/'pages.tsv','w') as f:
    ww=csv.DictWriter(f,fieldnames=list(meta[0]),delimiter='\t',lineterminator='\n');ww.writeheader();ww.writerows(meta)
