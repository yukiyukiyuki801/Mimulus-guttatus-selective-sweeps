"""replace SNP-level XP-EHH in the atlas tracks by 25-kb window values (user request), the same
summary used in the enrichment test: per 25-kb window the maximum XP-EHH (derived focal group) or the maximum of -XP-EHH (ancestral
focal group), i.e. the strongest longer-haplotype signal in the focal group. Reference line = genome-wide 95th percentile of these
window values for that group."""
import csv,gzip,math,collections,numpy as np
from pathlib import Path
S=Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans');V=S/'candidate_genes_current_rules_20261205/data_v2'
P=list(csv.DictReader(open(V/'pages.tsv'),delimiter='\t'))
W={}
for pair in ('north','south','coast'):
    mx=collections.defaultdict(lambda:-1e9);mn=collections.defaultdict(lambda:1e9)
    for r in csv.DictReader(gzip.open(S/f'sweep_window_stat_enrichment_20261205/results/xpehh_{pair}.tsv.gz','rt'),delimiter='\t'):
        try:v=float(r['XPEHH'])
        except ValueError:continue
        if not math.isfinite(v):continue
        k=(r['CHR'],int(float(r['POSITION']))//25000*25000);mx[k]=max(mx[k],v);mn[k]=min(mn[k],v)
    W[pair]=(dict(mx),{k:-v for k,v in mn.items()})
    print(pair,len(mx),flush=True)
for m in P:
    pair=m['group'].split()[0].lower();D=W[pair][0] if m['group'].endswith('der') else W[pair][1]
    ref=float(np.quantile(list(D.values()),.95));s=int(m['window_start0']);c=m['chrom'];pid=int(m['page'])
    f=V/f'p{pid:02d}_tracks.tsv';rows=[r for r in csv.DictReader(open(f),delimiter='\t') if r['stat']!='XPEHH']
    for st in range((s-250000)//25000*25000,s+300000,25000):
        if (c,st) in D:rows.append(dict(stat='XPEHH',series=m['group'],start=st,end=st+25000,value=D[(c,st)]))
    with open(f,'w') as o:
        w=csv.DictWriter(o,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    f=V/f'p{pid:02d}_refs.tsv';rr=[r for r in csv.DictReader(open(f),delimiter='\t')]
    for r in rr:
        if r['stat']=='XPEHH':r['value']=ref
    with open(f,'w') as o:
        w=csv.DictWriter(o,fieldnames=list(rr[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rr)
print('patched',len(P))
