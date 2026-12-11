"""trait-related functional categories for genes in current diPloSHIC sweep windows, defined in
advance by explicit GO Biological Process terms (user choice; cf. Xiao et al. 2023 PNAS Fig 3E, whose categories were GO-informed but
hand-picked). A gene belongs to a category if any of its GO annotations (IM62 v3.1 release annotation, plus GO Biological Process annotations of the
Arabidopsis best hit from the GO Consortium TAIR GAF; best-hit transfer is putative) equals a category term or descends from it (go-basic.obo, is_a and part_of, as in the enrichment pipeline).
Genes can fall in more than one category. Background = all genes in kept 50-kb targets of the group, for the expected fraction."""
import csv,collections
S='/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans';O=f'{S}/candidate_genes_current_rules_20261205/go_categories'
CAT={'Flowering and reproduction':['GO:0009908','GO:0048573','GO:0009555','GO:0010228'],
     'Temperature response':['GO:0009409','GO:0009408'],
     'Water, osmotic and ABA response':['GO:0009414','GO:0006970','GO:0009737'],
     'Phenylpropanoid, flavonoid, terpenoid and UV':['GO:0009698','GO:0009813','GO:0016114','GO:0009411'],
     'Cuticle and wax':['GO:0010025','GO:0010143','GO:0042335']}
terms={};cur=None
for line in open(f'{S}/sweep_gene_functional_annotation_20261111/enrichment_inputs/go-basic.obo'):
    line=line.strip()
    if line=='[Term]':cur={'parents':[]};continue
    if cur is None:continue
    if line.startswith('id: '):cur['id']=line[4:];terms[cur['id']]=cur
    elif line.startswith('name: '):cur['name']=line[6:]
    elif line.startswith('is_a: '):cur['parents'].append(line.split()[1])
    elif line.startswith('relationship: part_of '):cur['parents'].append(line.split()[2])
    elif line=='' :cur=None
anc={}
def ancestors(t):
    if t in anc:return anc[t]
    a={t}
    for p in terms.get(t,{}).get('parents',[]):a|=ancestors(p)
    anc[t]=a;return a
# Arabidopsis GO (GO Consortium TAIR GAF, go_categories/inputs/tair.gaf.gz, generated 2026-05-21): Biological Process annotations of each
# Mimulus gene's Arabidopsis best hit (release annotation), excluding NOT qualifiers and ND evidence; plus the release GO terms.
import gzip
tair=collections.defaultdict(set)
for line in gzip.open(f'{O}/inputs/tair.gaf.gz','rt'):
    if line.startswith('!'):continue
    a=line.rstrip('\n').split('\t')
    if a[8]!='P' or 'NOT' in a[3] or a[6]=='ND':continue
    tair[a[1].upper()].add(a[4])
gene_go={}
for r in csv.DictReader(open(f'{S}/sweep_gene_functional_annotation_20261111/results/genome_gene_annotations.tsv'),delimiter='\t'):
    own=[x for x in r['GO'].replace(';',',').replace(' ',',').split(',') if x.startswith('GO:')]
    at=r['Arabidopsis_id'].split('.')[0].upper() if r['Arabidopsis_id'] else ''
    gene_go[r['gene_id']]=own+sorted(tair.get(at,()))
def cats(g):
    A=set().union(*[ancestors(t) for t in gene_go.get(g,[])]) if gene_go.get(g) else set()
    return [c for c,ids in CAT.items() if A & set(ids)]
cand=list(csv.DictReader(open(f'{S}/candidate_genes_current_rules_20261205/results/candidate_genes_current_windows.tsv'),delimiter='\t'))
rows=[]
for r in cand:
    for c in cats(r['gene_id']):
        rows.append(dict(category=c,group=r['group'],chrom=r['chrom'],gene_id=r['gene_id'],gene_start0=r['gene_start0'],gene_end0=r['gene_end0'],
            window_start0=r['window_start0'],sweep_type=r['type'],score=r['score'],n_signals_top5=r['n_signals_top5'],Arabidopsis_id=r['Arabidopsis_id'],
            Arabidopsis_function=r['Arabidopsis_function'],FST_pct=r['FST_pct'],PBS_pct=r['PBS_pct'],XPEHH_pct=r['XPEHH_pct'],GEA_top5=r['GEA_top5']))
with open(f'{O}/sweep_genes_by_GO_category.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
# background: genes in kept targets per group
keep=set()
for r in csv.DictReader(open(f'{S}/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv'),delimiter='\t'):
    if r['keep_primary']=='True':keep.add((r['group'],r['chrom'],int(r['start0'])))
GL={'north_anc_node672':'North anc','north_der_node968':'North der','south_anc_node1145_noSCH':'South anc','south_der_node1194':'South der','coast_anc_node997':'Coast anc','coast_der_node1057':'Coast der'}
bg=collections.defaultdict(set)
for r in csv.DictReader(open(f'{S}/sweep_gene_functional_annotation_20261111/results/eligible_window_gene_overlaps.tsv'),delimiter='\t'):
    if (r['group'],r['chrom'],int(r['target_start0'])) in keep:bg[GL[r['group']]].add(r['gene_id'])
fg=collections.defaultdict(set)
for r in cand:fg[r['group']].add(r['gene_id'])
summ=[]
for g in GL.values():
    bc=collections.Counter(c for x in bg[g] for c in cats(x));fc=collections.Counter(c for x in fg[g] for c in cats(x))
    for c in CAT:summ.append(dict(group=g,category=c,sweep_genes=fc[c],sweep_genes_total=len(fg[g]),background_genes=bc[c],background_total=len(bg[g]),
        ratio=round((fc[c]/len(fg[g]))/(bc[c]/len(bg[g])),2) if bc[c] and fg[g] else ''))
with open(f'{O}/GO_category_counts.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(summ[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(summ)
with open(f'{O}/category_definitions.tsv','w') as f:
    f.write('category\tGO_id\tGO_name\n')
    for c,ids in CAT.items():
        for i in ids:f.write(f"{c}\t{i}\t{terms[i]['name']}\n")
print(len(rows),'gene-category rows')
for x in summ:print(x['group'],x['category'][:28],x['sweep_genes'],x['background_genes'],x['ratio'])
