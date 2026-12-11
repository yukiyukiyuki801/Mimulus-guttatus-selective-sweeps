"""g:Profiler g:SCS enrichment rerun with the CURRENT diPloSHIC window rules.
Foregrounds per group: genes overlapping kept 50-kb targets (keep_primary: >= 200 SNPs, >= 30% callable) with P(hard)+P(soft) >= 0.9,
split by the shared 3-fold rule: hard, soft, ambiguous, and all (any type; ambiguous included, user decision).
Background per group: all genes overlapping that group's kept targets (same filter, any score). Same native custom-GMT method,
sources and term memberships as the original run (run.py, imported unchanged); term memberships are restricted to the
group background (>= 5 genes, as in the original) and the bookkeeping universe term is replaced by the new background so the effective domain equals the group background. Results: results/current_rules_*."""
import importlib.util,json,hashlib,csv,collections,math,sys
from pathlib import Path
import numpy as np
from scipy.stats import hypergeom
spec=importlib.util.spec_from_file_location('g',Path(__file__).with_name('run.py'));G=importlib.util.module_from_spec(spec);spec.loader.exec_module(G)
R=G.R;S=R.parents[1];I=R/'inputs/current_rules';I.mkdir(exist_ok=True)
keep={};score={}
for r in csv.DictReader(open(S/'hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv'),delimiter='\t'):
    if r['keep_primary']!='True':continue
    ph,ps=float(r['prob_hard']),float(r['prob_soft']);k=(r['group'],r['chrom'],int(r['start0']))
    keep[k]='none' if ph+ps<0.9 else 'hard' if ph>=3*ps else 'soft' if ps>=3*ph else 'ambiguous'
bg=collections.defaultdict(set);fg=collections.defaultdict(lambda:collections.defaultdict(set))
for r in csv.DictReader(open(R.parent/'results/eligible_window_gene_overlaps.tsv'),delimiter='\t'):
    k=(r['group'],r['chrom'],int(r['target_start0']))
    if k not in keep:continue
    bg[r['group']].add(r['gene_id']);t=keep[k]
    if t!='none':fg[r['group']][t].add(r['gene_id']);fg[r['group']]['all'].add(r['gene_id'])
orig=[s for s in G.all_sources() if s['background_hash']=='6d869b42ba6e']
sources=[];queries=[];backgrounds={}
for grp in sorted(bg):
    B=sorted(bg[grp]);h=hashlib.sha256(('cr_'+grp+'|'.join(B)).encode()).hexdigest()[:12];backgrounds[h]=B
    for s in orig:
        Bs=set(B);lines=[]
        for l in Path(s['gmt']).read_text().splitlines():
            a=l.split('\t')
            if a[0]=='CH4_ALL_BACKGROUND_BOOKKEEPING':continue
            g=[x for x in a[2:] if x in Bs]
            if len(g)>=5:lines.append('\t'.join(a[:2]+g))   # terms restricted to the group background, >= 5 background genes as in the original
        lines.append('CH4_ALL_BACKGROUND_BOOKKEEPING\tTechnical universe term; not a biological category\t'+'\t'.join(B))
        p=I/f"CH4CR_{s['source']}_{h}.gmt";p.write_text('\n'.join(lines)+'\n')
        sources.append(dict(source=s['source'],background_hash=h,background_genes=len(B),gmt=str(p),group=grp))
    for t in ('all','hard','soft','ambiguous'):
        genes=sorted(fg[grp][t])
        if len(genes)<5:continue
        qh=hashlib.sha256((grp+t+'|'.join(genes)).encode()).hexdigest()[:12]
        queries.append(dict(group=grp,sweep_set=t,background_hash=h,query_id='cr_'+qh,genes=genes))
G.write(I/'sources.json',sources);G.write(I/'queries.json',queries);G.write(I/'backgrounds.json',backgrounds)
def profile(source,org,batch,method):
    payload=dict(organism=org,query={q['query_id']:q['genes'] for q in batch},background=backgrounds[source['background_hash']],domain_scope='custom',
        significance_threshold_method=method,all_results=True,ordered=False,no_evidences=True,combined=False,user_threshold=.05,
        measure_underrepresentation=False,no_iea=False,numeric_ns='',sources=None,output='json')
    d=hashlib.sha256(json.dumps(payload,sort_keys=True).encode()).hexdigest()[:20]
    return G.post('profile_'+source['source']+'_'+source['background_hash']+'_'+method+'_'+d,'profile',payload)
out=[];cov=[]
for s in sources:
    org=G.post('upload_'+s['source']+'_'+s['background_hash']+'_'+hashlib.sha256(Path(s['gmt']).read_bytes()).hexdigest()[:10],'custom',dict(gmt=Path(s['gmt']).read_text(),name=Path(s['gmt']).name))['organism']
    qq=[q for q in queries if q['background_hash']==s['background_hash']];terms,names=G.source_terms(s)
    res={m:profile(s,org,qq,m) for m in ('g_SCS','fdr')}
    for m in res:G.validate(s,qq,res[m])
    bio=[t for t in terms if t!='CH4_ALL_BACKGROUND_BOOKKEEPING'];M=s['background_genes']
    for q in qq:
        f=set(q['genes']);n=len(f);r={m:{x['native']:x for x in res[m]['result'] if x['query']==q['query_id']} for m in res}
        for t in bio:
            k=len(f&terms[t])
            if not k:continue
            out.append(dict(group=q['group'],sweep_set=q['sweep_set'],source=s['source'],term_id=t,term_name=names[t],background_genes=M,foreground_genes=n,
                background_term_genes=len(terms[t]),foreground_term_genes=k,fold=round(k/n/(len(terms[t])/M),3),
                p_raw=float(hypergeom.sf(k-1,M,len(terms[t]),n)),gSCS_adjusted_p=r['g_SCS'].get(t,{}).get('p_value',1.),FDR=r['fdr'].get(t,{}).get('p_value',1.),
                genes=';'.join(sorted(f&terms[t]))))
        cov.append(dict(group=q['group'],sweep_set=q['sweep_set'],source=s['source'],background_genes=M,foreground_genes=n,
            significant_gSCS=sum(1 for t,x in r['g_SCS'].items() if t!='CH4_ALL_BACKGROUND_BOOKKEEPING' and x['p_value']<.05)))
    print(s['source'],s['group'],flush=True)
G.table(R/'results/current_rules_all_terms.tsv',out);G.table(R/'results/current_rules_summary.tsv',cov)
G.table(R/'results/current_rules_significant_gSCS.tsv',[x for x in out if x['gSCS_adjusted_p']<.05] or [dict(note='none')])
