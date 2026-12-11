"""controls and extra statistics at diPloSHIC sweep windows, same design as enrich.py.
gene density as coding fraction of the 25-kb window (continuous; gene counts per window tie heavily; both tails; background-selection / gene-richness control); observed heterozygosity per bp
(low tail) and Fis (high tail; selfing / ROH control), from results/het_fis_25kb.tsv (original called genotypes, sites with >= 50%
called diploids); XP-EHH (rehh, der vs anc of the same clade, genome-wide standardized): per 25-kb window the maximum (derived
selection; tested for derived groups) and the minimum (ancestral selection; tested for ancestral groups, low tail)."""
import csv,gzip,math,os,numpy as np
from collections import defaultdict
S='/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans';O=f'{S}/sweep_window_stat_enrichment_20261205/results'
rng=np.random.default_rng(20261205)
T=defaultdict(dict)
for r in csv.DictReader(open(f'{S}/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv'),delimiter='\t'):
    if r['keep_primary']!='True':continue
    ph,ps=float(r['prob_hard']),float(r['prob_soft'])
    T[r['group']][(r['chrom'],int(r['start0']))]='none' if ph+ps<0.9 else 'hard' if ph>=3*ps else 'soft' if ps>=3*ph else 'ambiguous'
fl=lambda x:(float(x) if x not in ('','NA','nan') and math.isfinite(float(x)) else None)
pass_=defaultdict(set)
for r in csv.DictReader(gzip.open(f'{S}/window_stats_25kb_callable30_20261108/results/group_stats_25kb.tsv.gz','rt'),delimiter='\t'):
    if r['pass_primary']=='True':pass_[r['group']].add((r['chrom'],int(r['start0'])))
V=defaultdict(dict)   # (group,stat) -> window -> value
gd={(r['chrom'],int(r['start0'])):fl(r['coding_fraction']) for r in csv.DictReader(open(f'{S}/window_stats_25kb_callable30_20261108/results/gene_CDS_annotations_25kb.tsv'),delimiter='\t')}
for g in T:
    for k in pass_[g]:
        if gd.get(k) is not None:V[(g,'coding_fraction')][k]=gd[k]
for r in csv.DictReader(open(f'{O}/het_fis_25kb.tsv'),delimiter='\t'):
    k=(r['chrom'],int(r['start0']))
    if k not in pass_[r['group']]:continue
    for s in ('Ho_per_bp','Fis'):
        v=fl(r[s])
        if v is not None:V[(r['group'],s)][k]=v
PAIR={'north':('north_anc_node672','north_der_node968'),'south':('south_anc_node1145_noSCH','south_der_node1194'),'coast':('coast_anc_node997','coast_der_node1057')}
for p,(a,d) in PAIR.items():
    f=f'{O}/xpehh_{p}.tsv.gz'
    if not os.path.exists(f):continue
    mx=defaultdict(lambda:-1e9);mn=defaultdict(lambda:1e9)
    for r in csv.DictReader(gzip.open(f,'rt'),delimiter='\t'):
        v=fl(r['XPEHH'])
        if v is None:continue
        k=(r['CHR'],int(float(r['POSITION']))//25000*25000);mx[k]=max(mx[k],v);mn[k]=min(mn[k],v)
    for k in mx:
        if k in pass_[d]:V[(d,'XPEHH_max')][k]=mx[k]
        if k in pass_[a]:V[(a,'XPEHH_min')][k]=mn[k]
TESTS=[('coding_fraction','high'),('coding_fraction','low'),('Ho_per_bp','low'),('Fis','high'),('XPEHH_max','high'),('XPEHH_min','low')]
rows=[]
for g in sorted(T):
    for stat,tail in TESTS:
        D=V.get((g,stat))
        if not D:continue
        keys=sorted(k for k in D if (k[0],k[1]//50000*50000) in T[g]);chrom=np.array([k[0] for k in keys]);v=np.array([D[k] for k in keys])
        typ=np.array([T[g][(k[0],k[1]//50000*50000)] for k in keys]);idx=[np.where(chrom==c)[0] for c in np.unique(chrom)]
        sh=[[rng.integers(len(ii)) for ii in idx] for _ in range(1000)]
        for q in (.05,.01):
            out=v>np.quantile(v,1-q) if tail=='high' else v<np.quantile(v,q)
            for name,lab in [('all',typ!='none'),('hard',typ=='hard'),('soft',typ=='soft')]:
                if lab.sum()<5:continue
                o=out[lab].mean();null=[]
                for s in sh:
                    L=np.empty_like(lab)
                    for ii,x in zip(idx,s):L[ii]=np.roll(lab[ii],x)
                    null.append(out[L].mean())
                mo=np.median(v[lab])-np.median(v[typ=='none']);mnull=[]
                for s in sh[:1000]:
                    L=np.empty_like(lab)
                    for ii,x in zip(idx,s):L[ii]=np.roll(lab[ii],x)
                    mnull.append(np.median(v[L])-np.median(v[~L]))
                mnull=np.array(mnull);p2=(1+np.sum(np.abs(mnull-mnull.mean())>=abs(mo-mnull.mean())))/1001
                rows.append(dict(median_diff=float(mo),p_median_two_sided=round(float(p2),4),group=g,stat=stat,tail=tail,quantile=q,sweep_set=name,windows=len(v),sweep_windows=int(lab.sum()),frac_in_tail=round(float(o),4),
                    enrichment=round(float(o/q),2),p=round(float((1+np.sum(np.array(null)>=o))/1001),4),median_sweep=float(np.median(v[lab])),median_other=float(np.median(v[typ=='none']))))
with open(f'{O}/extra_stat_tail_enrichment_diploshic.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
