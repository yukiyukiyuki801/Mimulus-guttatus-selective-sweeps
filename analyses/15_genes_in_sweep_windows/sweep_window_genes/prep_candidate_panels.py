"""data for candidate-gene panels (current sweep windows).
Core SNP per gene: same rule as climate_candidate_haplotype_tables_20261111/prepare.py (matched pair-only phases; >= 80% called
diploids in both groups of the pair; prefer gene-body SNPs with >= 2 copies of each state in the focal group; maximize the focal-minus-
sister frequency difference of the focal-enriched allele; then call rate, minor count, distance to gene centre). Not a causal claim.
Six-group frequency of the focal-enriched base: original called genotypes (no imputation) of each pair (relate_*/inputs/<chrom>/
original.npz), matched by position and REF/ALT. EHH (both core alleles, focal and sister group): sum n_h(n_h-1)/[n(n-1)] over
extended haplotypes, both directions to 300 kb, all pair phase sites, physical distance (same definition as the validated earlier
tables). Regional diPloSHIC P(hard)+P(soft): all 50-kb targets within 1 Mb for the six groups (H6, keep flag retained)."""
import json,glob,csv,numpy as np
from pathlib import Path
S=Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans');O=S/'candidate_genes_current_rules_20261205/data'
PAIRS={'north':S/'relate_north_current_windows_20261107','coast':S/'relate_coast_south_extension_20261110/coast','south':S/'relate_coast_south_extension_20261110/south'}
GROUPS={'north':('North anc','North der'),'south':('South anc','South der'),'coast':('Coast anc','Coast der')}
HID={'north_anc_node672':'North anc','north_der_node968':'North der','south_anc_node1145_noSCH':'South anc','south_der_node1194':'South der','coast_anc_node997':'Coast anc','coast_der_node1057':'Coast der'}
C=[('North der','Migut.02G169200','SLD1-like desaturase'),('North anc','Migut.02G022600','CIB1-like bHLH'),('North anc','Migut.02G022900','CCR2-like RNA-binding'),
   ('North anc','Migut.12G115600','FSD3-like Fe SOD'),('North anc','Migut.09G034800','WRKY72-like'),('North anc','Migut.03G059900','KCS4-like'),
   ('South der','Migut.04G114600','4CL2-like'),('South der','Migut.02G145500','GATA2-like'),('South der','Migut.14G234000','FAR (male sterility)-like'),
   ('South der','Migut.10G068400','CMO-like'),('South anc','Migut.03G085900','VIT-like'),('Coast der','Migut.04G035100','BI-1-like'),
   ('Coast der','Migut.06G023300','RCAR3-like'),('Coast der','Migut.02G059900','KUP7-like'),('Coast der','Migut.13G088200','CorA Mg transporter-like'),
   ('Coast anc','Migut.10G074000','CAS1-like'),('South der','Migut.14G212600','GSL12-like'),('North anc','Migut.13G024400','HXXXD acyltransferase')]
cand={(r['group'],r['gene_id']):r for r in csv.DictReader(open(S/'candidate_genes_current_rules_20261205/results/candidate_genes_current_windows.tsv'),delimiter='\t')}
H6=[r for r in csv.DictReader(open(S/'hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv'),delimiter='\t')]
def load(pair,chrom,a,b):
    parts=[]
    for blk in range(a//1000000,(b-1)//1000000+1):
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
        for sign,idx in ((-1,np.arange(core-1,-1,-1)),(1,np.arange(core+1,len(pos)))):
            lab=np.zeros(n,np.int64)
            for i in idx:
                if abs(pos[i]-pos[core])>300000:break
                _,lab,cnt=np.unique(lab*2+h[i,t],return_inverse=True,return_counts=True);v=float(np.sum(cnt*(cnt-1))/(n*(n-1)))
                out.append((allele,int(pos[i]-pos[core]),v,n))
                if v==0:break
    return out
meta=[]
for ci,(grp,gene,label) in enumerate(C,1):
    r=cand[(grp,gene)];chrom=r['chrom'];pair=grp.split()[0].lower();fi=GROUPS[pair].index(grp);sis=GROUPS[pair][1-fi]
    gs,ge=int(r['gene_start0']),int(r['gene_end0']);ws=int(r['window_start0'])
    na=len(json.loads((PAIRS[pair]/'design/contract.json').read_text())['groups']['anc'])
    d=load(pair,chrom,max(0,ws-350000),ws+400000);pos=d['positions'];h=d['haplotypes']
    nA,nD=d['called_anc'],d['called_der'];fA,fD=d['freq_anc'],d['freq_der'];nhA=2*na;nhD=h.shape[1]-nhA
    ff,fs=(fA,fD) if fi==0 else (fD,fA);nf,nfh=(nA,nhA) if fi==0 else (nD,nhD)
    diff=ff-fs;good=(nA>=.8*nhA)&(nD>=.8*nhD)&(np.abs(diff)>0)
    ing=(pos>=gs)&(pos<ge);inw=(pos>=ws)&(pos<ws+50000);minor=np.minimum(ff*nf,(1-ff)*nf);bal=minor>=2-1e-8
    tier=np.where(ing&good&bal,0,np.where(ing&good,1,np.where(inw&good&bal,2,np.where(inw&good,3,99))))
    idx=[i for i in np.flatnonzero(tier<99)];centre=(gs+ge)/2
    idx.sort(key=lambda i:(int(tier[i]),-abs(diff[i]),-min(nA[i]/nhA,nD[i]/nhD),-minor[i],abs(pos[i]-centre)))
    core=idx[0];state=1 if diff[core]>0 else 0
    base=(d['REF'][core] if d['flip'][core] else d['ALT'][core]) if state==1 else (d['ALT'][core] if d['flip'][core] else d['REF'][core])
    freqs=[]
    for p,root in PAIRS.items():
        z=np.load(root/'inputs'/chrom/'original.npz');k=np.searchsorted(z['positions'],pos[core]);n_a=len(json.loads((root/'design/contract.json').read_text())['groups']['anc'])
        ok=k<len(z['positions']) and z['positions'][k]==pos[core] and z['REF'][k]==d['REF'][core] and z['ALT'][k]==d['ALT'][core]
        for gi,sl in enumerate((slice(0,n_a),slice(n_a,None))):
            if not ok:freqs.append(dict(group=GROUPS[p][gi],freq=None,called_chrom=0));continue
            g=z['genotypes'][k,sl,:];valid=(g>=0).all(1);alt=g[valid].sum();n=2*valid.sum()
            fa=alt/n if n else None;freqs.append(dict(group=GROUPS[p][gi],freq=(fa if base==d['ALT'][core] else 1-fa) if fa is not None else None,called_chrom=int(n)))
    rows=[]
    for name,tips in ((grp,range(0,nhA) if fi==0 else range(nhA,h.shape[1])),(sis,range(nhA,h.shape[1]) if fi==0 else range(0,nhA))):
        for allele,dist,v,n in ehh(h,pos,core,list(tips)):rows.append(dict(group=name,allele='focal-enriched' if allele==state else 'other',distance_bp=dist,EHH=v,n_haplotypes=n))
    reg=[dict(group=HID[x['group']],start0=int(x['start0']),score=float(x['central_sweep_score']),prob_hard=float(x['prob_hard']),prob_soft=float(x['prob_soft']),keep=x['keep_primary']=='True')
         for x in H6 if x['chrom']==chrom and abs(int(x['start0'])-ws)<=1000000]
    m=dict(id=ci,group=grp,sister=sis,gene_id=gene,label=label,function=r['Arabidopsis_function'],chrom=chrom,gene_start0=gs,gene_end0=ge,window_start0=ws,type=r['type'],score=float(r['score']),
           core_position1=int(pos[core])+1,core_in_gene=bool(ing[core]),enriched_base=str(base),diff=float(abs(diff[core])),signals=r['n_signals_top5'],
           FST_pct=r['FST_pct'],PBS_pct=r['PBS_pct'],XPEHH_pct=r['XPEHH_pct'],GEA_top5=r['GEA_top5'],CLR_pct=r['CLR_pct'],HaploSweep_WZA_p=r['HaploSweep_WZA_p'])
    meta.append(m)
    for name,data in (('freq',freqs),('ehh',rows),('region',reg)):
        with open(O/f'cand{ci:02d}_{name}.tsv','w') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(data)
    print(ci,grp,gene,label,m['core_position1'],m['core_in_gene'],round(m['diff'],2),flush=True)
with open(O/'candidates_meta.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(meta[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(meta)
