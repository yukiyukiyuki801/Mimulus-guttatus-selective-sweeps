"""Exact six-group frequencies and per-map-population called-group composition."""
from pathlib import Path
import csv,json,collections,numpy as np
from cyvcf2 import VCF
r=Path(__file__).resolve().parents[1];base=r.parents[1]
def rd(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def tab(p,rr):
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rr[0]),delimiter='\t');w.writeheader();w.writerows(rr)
group=dict(x.strip().split('\t') for x in open(base/'selection_scans/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv') if x.strip());assert len(group)==131
order=['coast_anc_node997','coast_der_node1057','north_anc_node672','north_der_node968','south_anc_node1145_noSCH','south_der_node1194'];outside='outside_six_groups'
colours=dict(zip(order,['#A1D99B','#009E73','#9ECAE1','#0072B2','#BCBDDC','#CC79A7']));colours[outside]='#BDBDBD'
labels=dict(zip(order,['Coast A','Coast D','North A','North D','South A','South D']));labels[outside]='Outside six groups'
(r/'design/group_colours.json').write_text(json.dumps(dict(order=order,colours=colours,labels=labels),indent=2)+'\n')
v=VCF(str(base/'smcpp_runs/smcpp_final/vcf/hutchinson_unfiltered.vcf.gz'));sid={s:i for i,s in enumerate(v.samples)};assert all(s in sid for s in group)
all_summ=[];mapqa=[];parity=0
for c in json.load(open(r/'design/cases.json')):
 out=r/'inputs'/c['gene_id'];core=json.load(open(out/'core.json'));recs=[z for z in v(f"{core['chrom']}:{core['position1']}-{core['position1']}") if z.POS==core['position1'] and z.REF==core['REF'] and z.ALT==[core['ALT']]];assert len(recs)==1;z=recs[0]
 gt=np.asarray(z.genotypes,dtype=int)[:,:2];depth=np.asarray(z.format('DP')).reshape(len(v.samples),-1)[:,0];valid=(gt>=0).all(1)&(gt<=1).all(1)&(depth>=3)
 if z.QUAL is None or z.QUAL<30:valid[:]=False
 allele=0 if core['enriched_base']==core['REF'] else 1;gg=[];sums=[]
 for g in order:
  ss=[s for s,q in group.items() if q==g];nn=kk=0
  for s in ss:
   i=sid[s];n=2 if valid[i] else 0;k=int((gt[i]==allele).sum()) if n else 0;nn+=n;kk+=k;gg.append(dict(gene_id=c['gene_id'],group=g,sample=s,complete_called=bool(n),called_chromosomes=n,enriched_allele_copies=k,original_GT='/'.join(map(str,gt[i])),depth=int(depth[i])))
  sums.append(dict(gene_id=c['gene_id'],group=g,label=labels[g],colour=colours[g],n_samples=len(ss),called_chromosomes=nn,enriched_allele_copies=kk,frequency=kk/nn if nn else '',enriched_base=core['enriched_base']))
 tab(out/'six_group_original_genotypes.tsv',gg);tab(out/'six_group_allele_frequencies.tsv',sums);all_summ.extend(sums)
 orig=rd(out/'map_original_genotypes.tsv');maps=rd(out/'map_populations.tsv');by=collections.defaultdict(collections.Counter)
 for x in orig:
  g=group.get(x['sample'],outside);by[x['population']][g]+=int(x['called_chromosomes'])
  if x['sample'] in group:
   q=next(a for a in gg if a['sample']==x['sample']);assert q['called_chromosomes']==int(x['called_chromosomes']);assert q['enriched_allele_copies']==(int(x['allele_count']) if x['allele_count'] else 0);parity+=1
 for x in maps:
  counts={g:by[x['population']][g] for g in order+[outside]};assert sum(counts.values())==int(x['called_chromosomes']);x['group_called_chromosome_counts']=json.dumps(counts,sort_keys=True)
 tab(out/'map_populations_group_rings.tsv',maps)
 mapqa.append(dict(gene_id=c['gene_id'],map_populations=len(maps),all_group_call_counts_match_pie_denominator=True,six_group_diploids=131))
v.close();tab(r/'results/six_group_allele_frequencies.tsv',all_summ)
(r/'results/group_pie_input_QA.json').write_text(json.dumps(dict(state='passed',cases=mapqa,map_sixgroup_shared_call_parities=parity,group_samples=131,map_samples=559,map_sixgroup_samples=100,map_outside_sixgroup_samples=459,group_ring_definition='Composition of original called chromosomes; unmatchedsamples retained as outside_six_groups',network_scope='Only primarymatchedpair tips;no independently phased pairs combined'),indent=2)+'\n');print('Prepared20genes/six-groupalleles; parity',parity)
