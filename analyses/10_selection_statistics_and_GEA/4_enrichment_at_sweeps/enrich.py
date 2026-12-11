"""(1) Enrichment of empirical outlier windows of pi, Tajima's D, FST and dxy at diPloSHIC
sweep windows; (2) overlap of diPloSHIC and HaploSweep sweep windows (pooled sweeps, plus hard/soft agreement).
Statistics: existing 25-kb windows (window_stats_25kb_callable30_20261108; pass_primary, >= 30% callable). pi and Tajima's D per
group (low tail = sweep-like); FST and dxy for the group's own der-anc pair (FST high tail; dxy both tails). Each 25-kb window is
assigned to its 50-kb diPloSHIC target in that group (keep_primary: >= 200 SNPs, >= 30% callable). diPloSHIC sweep =
P(hard)+P(soft) >= 0.9; hard/soft by the 3-fold rule. HaploSweep sweep = WZA top 1% (WZA_p <= 0.01; 5% as sensitivity) on the same
filtered targets (haplosweep_empirical_typing_20261126). Enrichment = observed / expected; p = 1,000 chromosome-wise
circular shifts of the diPloSHIC labels (keeps clustering of neighbouring windows)."""
import gzip,csv,math,numpy as np
from collections import defaultdict
S='/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans';OUT=f'{S}/sweep_window_stat_enrichment_20261205/results'
G={'north':('north_anc_node672','north_der_node968'),'south':('south_anc_node1145_noSCH','south_der_node1194'),'coast':('coast_anc_node997','coast_der_node1057')}
grp2pair={g:p for p,gs in G.items() for g in gs};rng=np.random.default_rng(20261205)
T=defaultdict(dict)
for r in csv.DictReader(open(f'{S}/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv'),delimiter='\t'):
    if r['keep_primary']!='True':continue
    ph,ps=float(r['prob_hard']),float(r['prob_soft'])
    T[r['group']][(r['chrom'],int(r['start0']))]='none' if ph+ps<0.9 else 'hard' if ph>=3*ps else 'soft' if ps>=3*ph else 'ambiguous'
def fl(x):
    try:v=float(x);return v if math.isfinite(v) else None
    except (TypeError,ValueError):return None
W=defaultdict(dict)   # group -> (chrom,start0) -> stats
for r in csv.DictReader(gzip.open(f'{S}/window_stats_25kb_callable30_20261108/results/group_stats_25kb.tsv.gz','rt'),delimiter='\t'):
    if r['pass_primary']=='True':W[r['group']][(r['chrom'],int(r['start0']))]=dict(pi=fl(r['pi']),tajimas_d=fl(r['tajimas_d']))
for r in csv.DictReader(gzip.open(f'{S}/window_stats_25kb_callable30_20261108/results/pair_stats_25kb.tsv.gz','rt'),delimiter='\t'):
    if r['pass_primary']!='True':continue
    a,b=r['group1'],r['group2']
    if grp2pair.get(a)!=grp2pair.get(b) or a not in grp2pair:continue
    for g in (a,b):
        d=W[g].setdefault((r['chrom'],int(r['start0'])),{});d['fst']=fl(r['fst']);d['dxy']=fl(r['dxy'])
def shifts(chrom):
    idx=[np.where(chrom==c)[0] for c in np.unique(chrom)];return idx,[[rng.integers(len(ii)) for ii in idx] for _ in range(1000)]
def roll(lab,idx,sh):
    L=np.empty_like(lab)
    for ii,s in zip(idx,sh):L[ii]=np.roll(lab[ii],s)
    return L
rows=[]
TESTS=[('pi','low'),('tajimas_d','low'),('fst','high'),('dxy','high'),('dxy','low')]
for g in sorted(T):
    for stat,tail in TESTS:
        keys=sorted(k for k,d in W[g].items() if d.get(stat) is not None and (k[0],k[1]//50000*50000) in T[g])
        chrom=np.array([k[0] for k in keys]);v=np.array([W[g][k][stat] for k in keys]);typ=np.array([T[g][(k[0],k[1]//50000*50000)] for k in keys])
        idx,sh=shifts(chrom)
        for q in (.05,.01):
            cut=np.quantile(v,1-q) if tail=='high' else np.quantile(v,q);out=v>cut if tail=='high' else v<cut
            for name,lab in [('all',typ!='none'),('hard',typ=='hard'),('soft',typ=='soft')]:
                if lab.sum()<5:continue
                o=out[lab].mean();null=np.array([out[roll(lab,idx,s)].mean() for s in sh])
                rows.append(dict(group=g,stat=stat,tail=tail,quantile=q,sweep_set=name,windows=len(v),sweep_windows=int(lab.sum()),
                    frac_in_tail=round(float(o),4),enrichment=round(float(o/q),2),p=round(float((1+np.sum(null>=o))/1001),4),
                    median_sweep=float(np.median(v[lab])),median_other=float(np.median(v[typ=='none']))))
def write(name,R):
    with open(f'{OUT}/{name}','w') as f:
        w=csv.DictWriter(f,fieldnames=list(R[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(R)
write('stat_tail_enrichment_diploshic.tsv',rows)
# (2) diPloSHIC x HaploSweep overlap on the same filtered 50-kb targets
ov=[]
for g in sorted(T):
    H={}
    for r in csv.DictReader(open(f'{S}/haplosweep_empirical_typing_20261126/results/windows_{g}.tsv'),delimiter='\t'):
        k=(r['chrom'],int(r['start0']))
        if k in T[g] and fl(r['WZA_p']) is not None:H[k]=(float(r['WZA_p']),r['type_votesum'])
    keys=sorted(H);chrom=np.array([k[0] for k in keys]);d=np.array([T[g][k] for k in keys]);idx,sh=shifts(chrom)
    dlab=d!='none'
    for q in (.01,.05):
        h=np.array([H[k][0]<=q for k in keys]);both=(dlab&h).sum();exp=dlab.sum()*h.sum()/len(keys)
        null=np.array([(roll(dlab,idx,s)&h).sum() for s in sh])
        ht=np.array([H[k][1] for k in keys]);m=dlab&h
        agree=sum(1 for i in np.where(m)[0] if d[i] in ('hard','soft') and ht[i]==d[i]);typed=sum(1 for i in np.where(m)[0] if d[i] in ('hard','soft') and ht[i] in ('hard','soft'))
        ov.append(dict(group=g,haplosweep_tail=q,targets=len(keys),diploshic_sweeps=int(dlab.sum()),haplosweep_sweeps=int(h.sum()),overlap=int(both),
            expected=round(float(exp),1),enrichment=round(float(both/exp),2) if exp else None,p=round(float((1+np.sum(null>=both))/1001),4),
            union=int((dlab|h).sum()),jaccard=round(float(both/(dlab|h).sum()),3),overlap_both_typed=typed,overlap_same_type=agree))
write('diploshic_haplosweep_overlap.tsv',ov)
# (3) SweepFinder2 CLR: maximum CLR per 50-kb target (sweepfinder2_six_groups_20261026, calibrated_window_scores max_CLR; one value
# per group x target), empirical top 5% / 1% within group on the kept targets; same circular-shift test at the 50-kb level.
clr=defaultdict(dict)
for r in csv.DictReader(open(f'{S}/sweepfinder2_six_groups_20261026/results/calibrated_window_scores.tsv'),delimiter='\t'):
    v=fl(r['max_CLR'])
    if v is not None:clr[r['group_id']][(r['chrom'],int(r['start0']))]=v
cr=[]
for g in sorted(T):
    keys=sorted(k for k in clr[g] if k in T[g]);chrom=np.array([k[0] for k in keys]);v=np.array([clr[g][k] for k in keys]);typ=np.array([T[g][k] for k in keys])
    idx,sh=shifts(chrom)
    for q in (.05,.01):
        out=v>np.quantile(v,1-q)
        for name,lab in [('all',typ!='none'),('hard',typ=='hard'),('soft',typ=='soft')]:
            if lab.sum()<5:continue
            o=out[lab].mean();null=np.array([out[roll(lab,idx,s)].mean() for s in sh])
            cr.append(dict(group=g,stat='CLR_max50kb',tail='high',quantile=q,sweep_set=name,windows=len(v),sweep_windows=int(lab.sum()),
                frac_in_tail=round(float(o),4),enrichment=round(float(o/q),2),p=round(float((1+np.sum(null>=o))/1001),4),
                median_sweep=float(np.median(v[lab])),median_other=float(np.median(v[typ=='none']))))
write('clr_tail_enrichment_diploshic.tsv',cr)
