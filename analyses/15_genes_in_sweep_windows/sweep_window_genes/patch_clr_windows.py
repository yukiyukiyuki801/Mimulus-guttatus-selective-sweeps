"""CLR shown like XP-EHH (user): per 25-kb window the maximum SweepFinder2 CLR (original 2-kb grid,
focal group); reference = genome-wide 95th percentile of these window maxima in the focal group."""
import csv,math,collections,numpy as np
from pathlib import Path
S=Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans');V=S/'candidate_genes_current_rules_20261205/data_v2'
HID={'north_anc_node672':'North anc','north_der_node968':'North der','south_anc_node1145_noSCH':'South anc','south_der_node1194':'South der','coast_anc_node997':'Coast anc','coast_der_node1057':'Coast der'}
W=collections.defaultdict(lambda:collections.defaultdict(lambda:-1.0))
for r in csv.DictReader(open(S/'sweepfinder2_six_groups_20261026/results/calibrated_position_scores.tsv'),delimiter='\t'):
    g=HID.get(r['group_id'])
    try:v=float(r['CLR'])
    except ValueError:continue
    if g and math.isfinite(v):k=(r['chrom'],(int(r['position1'])-1)//25000*25000);W[g][k]=max(W[g][k],v)
ref={g:float(np.quantile(list(D.values()),.95)) for g,D in W.items()}
for m in csv.DictReader(open(V/'pages.tsv'),delimiter='\t'):
    g,c,s,pid=m['group'],m['chrom'],int(m['window_start0']),int(m['page']);D=W[g]
    f=V/f'p{pid:02d}_tracks.tsv';rows=[r for r in csv.DictReader(open(f),delimiter='\t') if r['stat']!='CLR']
    for st in range((s-250000)//25000*25000,s+300000,25000):
        if (c,st) in D:rows.append(dict(stat='CLR',series=g,start=st,end=st+25000,value=D[(c,st)]))
    with open(f,'w') as o:
        w=csv.DictWriter(o,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    f=V/f'p{pid:02d}_refs.tsv';rr=list(csv.DictReader(open(f),delimiter='\t'))
    for r in rr:
        if r['stat']=='CLR':r['value']=ref[g]
    with open(f,'w') as o:
        w=csv.DictWriter(o,fieldnames=list(rr[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rr)
print(ref)
