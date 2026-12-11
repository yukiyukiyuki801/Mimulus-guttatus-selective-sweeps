"""candidate genes in CURRENT diPloSHIC sweep windows with their selection signals.
Windows: kept 50-kb targets (>= 200 SNPs, >= 30% callable) with P(hard)+P(soft) >= 0.9, any type (hard / soft / ambiguous; user:
ambiguous is fine). Genes: all genes overlapping those windows (sweep_gene_functional_annotation_20261111 eligible overlaps).
Signals per window, as genome-wide percentiles within the group (25-kb pass_primary windows; the stronger of the two 25-kb halves):
FST (own der-anc pair), PBS (own trio branch), pi (low), XP-EHH (der: max; anc: -min), GEA WZA (top 1% / 5% any PC, 25-kb),
SweepFinder2 max CLR (50-kb, percentile within group), HaploSweep WZA p (same 50-kb target). n_signals_top5 = number of independent signals in their top 5%:
differentiation (FST or PBS), XP-EHH, GEA, CLR, HaploSweep (pi is a diPloSHIC input, so not counted). Function: Arabidopsis best hit / native
annotation (putative, not confirmed orthology)."""
import csv,gzip,math,collections,numpy as np
S='/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans';O=f'{S}/candidate_genes_current_rules_20261205/results'
fl=lambda x:(float(x) if x not in ('','NA','nan','None') and math.isfinite(float(x)) else None)
GL={'north_anc_node672':'North anc','north_der_node968':'North der','south_anc_node1145_noSCH':'South anc','south_der_node1194':'South der','coast_anc_node997':'Coast anc','coast_der_node1057':'Coast der'}
PAIR={'north':('north_anc_node672','north_der_node968'),'south':('south_anc_node1145_noSCH','south_der_node1194'),'coast':('coast_anc_node997','coast_der_node1057')}
g2p={g:(p,i) for p,gs in PAIR.items() for i,g in enumerate(gs)}
TRIO={'north':'north_der_vs_anc_ref_southanc','south':'south_der_vs_anc_ref_northanc','coast':'coast_der_vs_anc_ref_northanc'}
win={}
for r in csv.DictReader(open(f'{S}/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv'),delimiter='\t'):
    if r['keep_primary']!='True':continue
    ph,ps=float(r['prob_hard']),float(r['prob_soft'])
    if ph+ps<0.9:continue
    win[(r['group'],r['chrom'],int(r['start0']))]=dict(score=round(ph+ps,4),P_hard=round(ph,3),P_soft=round(ps,3),type='hard' if ph>=3*ps else 'soft' if ps>=3*ph else 'ambiguous')
# 25-kb statistics -> percentile per group
raw=collections.defaultdict(dict)   # (group,stat) -> (chrom,start) -> value (oriented so that high = sweep-like)
for r in csv.DictReader(gzip.open(f'{S}/window_stats_25kb_callable30_20261108/results/group_stats_25kb.tsv.gz','rt'),delimiter='\t'):
    if r['pass_primary']=='True' and fl(r['pi']) is not None:raw[(r['group'],'pi_low')][(r['chrom'],int(r['start0']))]=-float(r['pi'])
for r in csv.DictReader(gzip.open(f'{S}/window_stats_25kb_callable30_20261108/results/pair_stats_25kb.tsv.gz','rt'),delimiter='\t'):
    if r['pass_primary']!='True' or fl(r['fst']) is None:continue
    for g in (r['group1'],r['group2']):
        if g in g2p and set((r['group1'],r['group2']))==set(PAIR[g2p[g][0]]):raw[(g,'FST')][(r['chrom'],int(r['start0']))]=float(r['fst'])
for r in csv.DictReader(gzip.open(f'{S}/pbs_moments_joint_trios_20261119/inputs/empirical_pbs.tsv.gz','rt'),delimiter='\t'):
    if r['pass_primary']!='True':continue
    for p,t in TRIO.items():
        if r['pbs_id']!=t:continue
        for role,g in (('focal',PAIR[p][1]),('comparison',PAIR[p][0])):
            v=fl(r['pbs_'+role])
            if v is not None:raw[(g,'PBS')][(r['chrom'],int(r['start0']))]=v
for p,(a,d) in PAIR.items():
    mx=collections.defaultdict(lambda:-1e9);mn=collections.defaultdict(lambda:1e9)
    for r in csv.DictReader(gzip.open(f'{S}/sweep_window_stat_enrichment_20261205/results/xpehh_{p}.tsv.gz','rt'),delimiter='\t'):
        v=fl(r['XPEHH'])
        if v is None:continue
        k=(r['CHR'],int(float(r['POSITION']))//25000*25000);mx[k]=max(mx[k],v);mn[k]=min(mn[k],v)
    for k in mx:raw[(d,'XPEHH')][k]=mx[k];raw[(a,'XPEHH')][k]=-mn[k]
pct={}
for key,D in raw.items():
    ks=list(D);v=np.array([D[k] for k in ks]);r=v.argsort().argsort()/(len(v)-1);pct[key]=dict(zip(ks,100*r))
gea=collections.defaultdict(lambda:(False,False))
for r in csv.DictReader(gzip.open(f'{S}/window_stats_25kb_callable30_20261108/results/GEA_author_WZA_25kb.tsv.gz','rt'),delimiter='\t'):
    k=(r['chrom'],int(r['start0']));a,b=gea[k];gea[k]=(a or r['empirical_top1pct']=='True',b or r['empirical_top5pct']=='True')
clr=collections.defaultdict(dict)
for r in csv.DictReader(open(f'{S}/sweepfinder2_six_groups_20261026/results/calibrated_window_scores.tsv'),delimiter='\t'):
    v=fl(r['max_CLR'])
    if v is not None:clr[r['group_id']][(r['chrom'],int(r['start0']))]=v
clrp={g:dict(zip(list(D),100*np.array(list(D.values())).argsort().argsort()/(len(D)-1))) for g,D in clr.items()}
hs={}
for g in GL:
    for r in csv.DictReader(open(f'{S}/haplosweep_empirical_typing_20261126/results/windows_{g}.tsv'),delimiter='\t'):
        hs[(g,r['chrom'],int(r['start0']))]=(fl(r['WZA_p']),r['type_votesum'])
ann={r['gene_id']:r for r in csv.DictReader(open(f'{S}/sweep_gene_functional_annotation_20261111/results/genome_gene_annotations.tsv'),delimiter='\t')}
rows=[];seen=set()
for r in csv.DictReader(open(f'{S}/sweep_gene_functional_annotation_20261111/results/eligible_window_gene_overlaps.tsv'),delimiter='\t'):
    k=(r['group'],r['chrom'],int(r['target_start0']))
    if k not in win or (k,r['gene_id']) in seen:continue
    seen.add((k,r['gene_id']));g=k[0];c,s=k[1],k[2];halves=[(c,s),(c,s+25000)]
    def best(stat):
        v=[pct.get((g,stat),{}).get(h) for h in halves];v=[x for x in v if x is not None];return round(max(v),1) if v else None
    fst,pbs,pil,xp=best('FST'),best('PBS'),best('pi_low'),best('XPEHH')
    g1=any(gea[h][0] for h in halves);g5=any(gea[h][1] for h in halves)
    cp=clrp.get(g,{}).get((c,s));cp=round(cp,1) if cp is not None else None
    hp,ht=hs.get(k,(None,''))
    # FST and PBS are built from the same allele frequencies, so they count as one signal (differentiation)
    n5=sum([(fst is not None and fst>=95) or (pbs is not None and pbs>=95),xp is not None and xp>=95,g5,cp is not None and cp>=95,hp is not None and hp<=0.05])
    a=ann.get(r['gene_id'],{})
    rows.append(dict(group=GL[g],chrom=c,window_start0=s,window_end0=s+50000,**win[k],gene_id=r['gene_id'],gene_start0=r['gene_start0'],gene_end0=r['gene_end0'],
        Arabidopsis_id=a.get('Arabidopsis_id',''),Arabidopsis_function=a.get('Arabidopsis_function',''),native_function=a.get('native_function','')[:150],
        FST_pct=fst,PBS_pct=pbs,XPEHH_pct=xp,pi_low_pct=pil,GEA_top1=g1,GEA_top5=g5,CLR_pct=cp,HaploSweep_WZA_p=hp,HaploSweep_type=ht,n_signals_top5=n5))
rows.sort(key=lambda x:(x['group'],-x['n_signals_top5'],-(x['FST_pct'] or 0)))
with open(f'{O}/candidate_genes_current_windows.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
print(len(rows),'gene-window rows')
