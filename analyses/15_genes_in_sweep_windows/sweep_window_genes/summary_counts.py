"""per-group and per-clade summary of current diPloSHIC sweep windows (kept targets, P(H)+P(S)
>= 0.9; hard/soft/ambiguous by the 3-fold rule), genes overlapping them, and genes in each GO-defined trait category.
Clade rows = union of the ancestral and derived groups (windows and genes counted once)."""
import csv,collections
from pathlib import Path
S=Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans');R=S/'candidate_genes_current_rules_20261205'
HID={'north_anc_node672':'North anc','north_der_node968':'North der','south_anc_node1145_noSCH':'South anc','south_der_node1194':'South der','coast_anc_node997':'Coast anc','coast_der_node1057':'Coast der'}
ORDER=list(HID.values());CATS=['Flowering and reproduction','Temperature response','Water, osmotic and ABA response','Phenylpropanoid, flavonoid, terpenoid and UV','Cuticle and wax']
kept=collections.Counter();win=collections.defaultdict(dict)
for r in csv.DictReader(open(S/'hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv'),delimiter='\t'):
    if r['keep_primary']!='True':continue
    g=HID[r['group']];kept[g]+=1
    if float(r['central_sweep_score'])>=0.9:
        h,s=float(r['prob_hard']),float(r['prob_soft']);t='hard' if h>=3*s else 'soft' if s>=3*h else 'ambiguous'
        win[g][(r['chrom'],int(r['start0']))]=t
genes=collections.defaultdict(set);gwin=collections.defaultdict(set)
for r in csv.DictReader(open(R/'results/candidate_genes_current_windows.tsv'),delimiter='\t'):
    if r['gene_id']:genes[r['group']].add(r['gene_id']);gwin[r['group']].add((r['chrom'],int(r['window_start0'])))
cat=collections.defaultdict(lambda:collections.defaultdict(set));cwin=collections.defaultdict(set)
for r in csv.DictReader(open(R/'go_categories/sweep_genes_by_GO_category.tsv'),delimiter='\t'):
    cat[r['group']][r['category']].add(r['gene_id']);cwin[r['group']].add((r['chrom'],int(r['window_start0'])))
rows=[]
def row(name,gs):
    W={};[W.update(win[g]) for g in gs]
    allg=set().union(*[genes[g] for g in gs]);cg={c:set().union(*[cat[g][c] for g in gs]) for c in CATS};anyc=set().union(*cg.values())
    d=dict(unit=name,kept_targets='/'.join(str(kept[g]) for g in gs),sweep_windows=len(W),
           hard=sum(1 for g in gs for t in win[g].values() if t=='hard'),soft=sum(1 for g in gs for t in win[g].values() if t=='soft'),
           ambiguous=sum(1 for g in gs for t in win[g].values() if t=='ambiguous'),
           windows_with_genes=len(set().union(*[gwin[g] for g in gs])),genes=len(allg),genes_in_any_category=len(anyc),
           windows_with_category_gene=len(set().union(*[cwin[g] for g in gs])))
    for c in CATS:d[c]=len(cg[c])
    rows.append(d)
for g in ORDER:row(g,[g])
for cl in ['North','South','Coast']:row(cl+' (anc + der)',[cl+' anc',cl+' der'])
with open(R/'results/sweep_window_gene_category_summary.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
for d in rows:print('\t'.join(str(v) for v in d.values()))
