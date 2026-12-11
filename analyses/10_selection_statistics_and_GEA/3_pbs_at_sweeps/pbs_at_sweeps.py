"""user decision: no demographic PBS calibration; test whether diPloSHIC sweep windows
are enriched in each branch's empirical PBS top 5% / 1%.
PBS: existing 25-kb Hudson-FST PBS (`../inputs/empirical_pbs.tsv.gz`, pass_primary, >= 30% callable) for the three trios
(focal der vs comparison anc, with reference). Each 25-kb window is assigned to the containing 50-kb diPloSHIC target of that
branch's own group (current reporting rules: keep_primary = >= 200 SNPs and >= 30% callable). Sweep sets: all = P(hard)+P(soft)
>= 0.9; hard / soft by the shared 3-fold rule. Background = all other kept targets. Enrichment = fraction of sweep windows above the
branch's genome-wide 95th / 99th PBS percentile divided by 5% / 1%. p = 1,000 chromosome-wise circular shifts of the sweep labels
(keeps the clustering of adjacent windows); one-sided for enrichment."""
import gzip,csv,math,numpy as np
from collections import defaultdict
C='/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
T=defaultdict(dict)
for r in csv.DictReader(open(f'{C}/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv'),delimiter='\t'):
    if r['keep_primary']!='True':continue
    ph,ps=float(r['prob_hard']),float(r['prob_soft'])
    t='none' if ph+ps<0.9 else 'hard' if ph>=3*ps else 'soft' if ps>=3*ph else 'ambiguous'
    T[r['group']][(r['chrom'],int(r['start0']))]=t
rows=[r for r in csv.DictReader(gzip.open(f'{C}/pbs_moments_joint_trios_20261119/inputs/empirical_pbs.tsv.gz','rt'),delimiter='\t') if r['pass_primary']=='True']
rng=np.random.default_rng(20261205);out=[]
for key in ['north_der_vs_anc_ref_southanc','south_der_vs_anc_ref_northanc','coast_der_vs_anc_ref_northanc']:
    R=[r for r in rows if r['pbs_id']==key]
    for role in ('focal','comparison','reference'):
        grp=R[0][role];chrom=[];pos=[];v=[];typ=[]
        for r in R:
            try:x=float(r['pbs_'+role])
            except ValueError:continue
            t=(r['chrom'],int(r['start0'])//50000*50000)
            if not math.isfinite(x) or t not in T[grp]:continue
            chrom.append(r['chrom']);pos.append(int(r['start0']));v.append(x);typ.append(T[grp][t])
        chrom=np.array(chrom);pos=np.array(pos);v=np.array(v);typ=np.array(typ)
        o=np.lexsort((pos,chrom));chrom,pos,v,typ=chrom[o],pos[o],v[o],typ[o]
        q95,q99=np.quantile(v,.95),np.quantile(v,.99);t5=v>q95;t1=v>q99
        idx=[np.where(chrom==c)[0] for c in np.unique(chrom)];shifts=[[rng.integers(len(ii)) for ii in idx] for _ in range(1000)]
        for name,lab in [('all',typ!='none'),('hard',typ=='hard'),('soft',typ=='soft')]:
            if lab.sum()==0:continue
            o5,o1=t5[lab].mean(),t1[lab].mean();n5=[];n1=[]
            for sh in shifts:
                L=np.empty_like(lab)
                for ii,s in zip(idx,sh):L[ii]=np.roll(lab[ii],s)
                n5.append(t5[L].mean());n1.append(t1[L].mean())
            out.append(dict(pbs_id=key,branch=role,group=grp,sweep_set=name,windows=len(v),sweep_windows=int(lab.sum()),
                frac_top5=round(float(o5),4),enrich_top5=round(float(o5/.05),2),p_top5=round(float((1+np.sum(np.array(n5)>=o5))/1001),4),
                frac_top1=round(float(o1),4),enrich_top1=round(float(o1/.01),2),p_top1=round(float((1+np.sum(np.array(n1)>=o1))/1001),4),
                median_PBS_sweep=round(float(np.median(v[lab])),4),median_PBS_other=round(float(np.median(v[~(typ!='none')])),4)))
with open('results/pbs_top_tail_enrichment_diploshic.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(out)
