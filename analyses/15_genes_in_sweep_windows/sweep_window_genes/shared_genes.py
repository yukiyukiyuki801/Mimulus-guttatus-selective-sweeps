"""genes in sweep windows of more than one group, with diPloSHIC support and core-allele frequency in
all six groups (for a heatmap). Gene sets: (1) P450 genes (Pfam PF00067) in sweep windows of >= 2 groups; (2) one named gene (or the
first gene) per window shared by North der and South der; (3) the 18 hand-picked candidates. Core SNP: same rule as before in the pair
of the first group (in GROUP order) in which the gene is a sweep; frequency of that group's enriched base in all six groups from the
original called genotypes. diPloSHIC: P(hard)+P(soft) of the gene's 50-kb target in every group (kept targets; NA if filtered)."""
import json,glob,csv,collections,numpy as np
from pathlib import Path
S=Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans');R=S/'candidate_genes_current_rules_20261205'
PAIRS={'north':S/'relate_north_current_windows_20261107','coast':S/'relate_coast_south_extension_20261110/coast','south':S/'relate_coast_south_extension_20261110/south'}
GROUPS={'north':('North anc','North der'),'south':('South anc','South der'),'coast':('Coast anc','Coast der')}
ORDER=['North anc','North der','South anc','South der','Coast anc','Coast der']
HID={'north_anc_node672':'North anc','north_der_node968':'North der','south_anc_node1145_noSCH':'South anc','south_der_node1194':'South der','coast_anc_node997':'Coast anc','coast_der_node1057':'Coast der'}
cand=list(csv.DictReader(open(R/'results/candidate_genes_current_windows.tsv'),delimiter='\t'))
ann={r['gene_id']:r for r in csv.DictReader(open(S/'sweep_gene_functional_annotation_20261111/results/genome_gene_annotations.tsv'),delimiter='\t')}
groups_of=collections.defaultdict(set);row_of={}
for r in cand:groups_of[r['gene_id']].add(r['group']);row_of.setdefault(r['gene_id'],r)
sets=collections.OrderedDict()
for g,grp in groups_of.items():
    if len(grp)>=2 and 'PF00067' in ann[g]['Pfam']:sets[g]='P450 shared'
nd=[r for r in cand if r['group']=='North der'];sd={(r['chrom'],r['window_start0']) for r in cand if r['group']=='South der'}
bywin=collections.defaultdict(list)
for r in nd:
    if (r['chrom'],r['window_start0']) in sd:bywin[(r['chrom'],r['window_start0'])].append(r)
for k,rs in bywin.items():
    named=[r for r in rs if r['Arabidopsis_function']] or rs;sets.setdefault(named[0]['gene_id'],'North der & South der shared window')
for l in csv.DictReader(open(R/'data/candidates_meta.tsv'),delimiter='\t'):sets.setdefault(l['gene_id'],'hand-picked candidate')
score={}
for r in csv.DictReader(open(S/'hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv'),delimiter='\t'):
    if r['keep_primary']=='True':score[(HID[r['group']],r['chrom'],int(r['start0']))]=float(r['central_sweep_score'])
def load(pair,chrom,a,b):
    parts=[]
    for blk in range(max(0,a)//1000000,(b-1)//1000000+1):
        f=PAIRS[pair]/'inputs'/chrom/f'block_{blk:03d}.npz'
        if f.exists():
            with np.load(f) as z:parts.append({k:z[k] for k in z.files})
    d={k:np.concatenate([p[k] for p in parts]) for k in parts[0]};k=(d['positions']>=a)&(d['positions']<b);return {x:v[k] for x,v in d.items()}
orig={}
out=[]
for gene,kind in sets.items():
    a=ann[gene];c=a['chrom'];gs,ge=int(a['gene_start0']),int(a['gene_end0']);ws=int(row_of[gene]['window_start0'])
    FOCAL={'Migut.02G169200':'North der','Migut.04G114600':'South der'}   # featured genes: core chosen in the group they are featured for
    focal=FOCAL.get(gene,[g for g in ORDER if g in groups_of[gene]][0]);pair=focal.split()[0].lower();fi=GROUPS[pair].index(focal)
    na=len(json.loads((PAIRS[pair]/'design/contract.json').read_text())['groups']['anc'])
    d=load(pair,c,ws-1000,ws+51000);pos=d['positions'];nA,nD=d['called_anc'],d['called_der'];fA,fD=d['freq_anc'],d['freq_der'];nhA=2*na;nhD=d['haplotypes'].shape[1]-nhA
    ff,fs=(fA,fD) if fi==0 else (fD,fA);nf=nA if fi==0 else nD;diff=ff-fs;good=(nA>=.8*nhA)&(nD>=.8*nhD)&(np.abs(diff)>0);minor=np.minimum(ff*nf,(1-ff)*nf);bal=minor>=2-1e-8
    ing=(pos>=gs)&(pos<ge);inw=(pos>=ws)&(pos<ws+50000);tier=np.where(ing&good&bal,0,np.where(ing&good,1,np.where(inw&good&bal,2,np.where(inw&good,3,99))))
    idx=sorted(np.flatnonzero(tier<99),key=lambda i:(int(tier[i]),-abs(diff[i]),abs(pos[i]-(gs+ge)/2)))
    if not idx:continue
    core=idx[0];state=1 if diff[core]>0 else 0
    base=(d['REF'][core] if d['flip'][core] else d['ALT'][core]) if state==1 else (d['ALT'][core] if d['flip'][core] else d['REF'][core])
    rec=dict(set=kind,gene_id=gene,label=(a['Arabidopsis_function'] or a['native_function'] or '')[:45],chrom=c,window_start0=ws,focal_group=focal,
             sweep_in=', '.join(g for g in ORDER if g in groups_of[gene]),core_position1=int(pos[core])+1,enriched_base=str(base),core_in_gene=bool(ing[core]))
    for p,root in PAIRS.items():
        key=(p,c)
        if key not in orig:orig[key]=np.load(root/'inputs'/c/'original.npz')
        z=orig[key];k=np.searchsorted(z['positions'],pos[core]);n_a=len(json.loads((root/'design/contract.json').read_text())['groups']['anc'])
        ok=k<len(z['positions']) and z['positions'][k]==pos[core] and z['REF'][k]==d['REF'][core] and z['ALT'][k]==d['ALT'][core]
        for gi,sl in enumerate((slice(0,n_a),slice(n_a,None))):
            G=GROUPS[p][gi]
            if ok:
                gg=z['genotypes'][k,sl,:];v=(gg>=0).all(1);n=2*v.sum();fa=gg[v].sum()/n if n else None
                rec['freq_'+G]=round((fa if base==d['ALT'][core] else 1-fa),3) if fa is not None else ''
            else:rec['freq_'+G]=''
    for G in ORDER:rec['score_'+G]=score.get((G,c,ws),'')
    out.append(rec);print(kind,gene,rec['label'][:30],rec['sweep_in'],flush=True)
with open(R/'results/shared_genes_six_groups.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(out)
