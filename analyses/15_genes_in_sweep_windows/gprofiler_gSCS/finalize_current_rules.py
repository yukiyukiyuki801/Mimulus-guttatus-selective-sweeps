"""Readable table of significant current-rules g:SCS terms (adjusted p < 0.05): Pfam names (InterPro API, results/pfam_names_current_rules.tsv),
number of distinct 50-kb sweep windows carrying the term genes (tandem gene clusters inflate gene counts; windows show independent support)."""
import csv,collections
R='/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/sweep_gene_functional_annotation_20261111'
pf=dict(l.rstrip('\n').split('\t') for l in open(f'{R}/gprofiler_gSCS/results/pfam_names_current_rules.tsv'))
win=collections.defaultdict(set)
for r in csv.DictReader(open(f'{R}/results/eligible_window_gene_overlaps.tsv'),delimiter='\t'):win[(r['group'],r['gene_id'])].add(r['window_id'])
rows=[r for r in csv.DictReader(open(f'{R}/gprofiler_gSCS/results/current_rules_significant_gSCS.tsv'),delimiter='\t')]
out=[]
for r in rows:
    g=r['genes'].split(';');w=set().union(*[win[(r['group'],x)] for x in g])
    out.append(dict(group=r['group'],sweep_set=r['sweep_set'],source=r['source'],term_id=r['term_id'],
        term_name=pf.get(r['term_id'],r['term_name']) if r['source']=='Pfam' else r['term_name'],genes_in_term=r['foreground_term_genes'],
        distinct_windows=len(w),fold=r['fold'],gSCS_adjusted_p=r['gSCS_adjusted_p'],genes=r['genes']))
out.sort(key=lambda x:(x['group'],x['sweep_set'],float(x['gSCS_adjusted_p'])))
with open(f'{R}/gprofiler_gSCS/results/current_rules_significant_readable.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(out)
