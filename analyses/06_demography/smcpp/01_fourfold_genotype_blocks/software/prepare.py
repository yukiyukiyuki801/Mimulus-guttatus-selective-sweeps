from common import *
from cyvcf2 import VCF
import numpy as np,collections,gzip

def main():
 assert not (R/'design/prepared.json').exists(),'Already prepared'
 registry=B/'selection_scans/species_level_introgression_20261113/design/samples.tsv'
 rr=[x for x in table(registry) if x['taxon'] not in ['ctlHut','ctlLab','Porch']]
 assert len({(x['dataset'],x['sample']) for x in rr})==len(rr)
 meta={x['BAM']:x for x in table(B/'metadata/939_with_population_names_with_adaptive_5_zone.reclassified.corrected_guttatus662.csv')}
 coords=table(B/'metadata/non_guttatus_110_coordinates_20261114.tsv')
 coord={x['line_ID']:x for x in coords}
 samples=[]
 for x in rr:
  p='';basis='unavailable'
  if x['dataset']=='hutchinson' and x['sample'] in meta and meta[x['sample']]['PopCode']:
   p=meta[x['sample']]['PopCode'];basis='original PopCode'
  elif x['sample'] in coord:
   q=coord[x['sample']]
   if q['latitude'] and q['longitude']:
    p='location_'+q['latitude']+'_'+q['longitude'];basis='documented shared collection coordinates'
  samples.append(dict(x,population=p,population_basis=basis))
 # Coordinate identity, never a guessed sample-name prefix, supplies laboratory population units.
 sample_index={(x['dataset'],x['sample']):x for x in samples}
 source_samples={d:sorted(x['sample'] for x in samples if x['dataset']==d) for d in SOURCES}
 sourceinfo={};identity=[]
 for d,vp in SOURCES.items():
  v=VCF(str(vp));sourceinfo[d]=dict(path=str(vp),original_n_samples=len(v.samples),selected=source_samples[d]);assert set(source_samples[d])<=set(v.samples)
  if d=='hutchinson':contigs=dict(zip(v.seqnames,v.seqlens))
  v.close();(R/f'design/{d}.samples.txt').write_text('\n'.join(source_samples[d])+'\n')
  for p in [vp,Path(str(vp)+('.csi' if d=='hutchinson' else '.tbi'))]:
   s=p.stat();identity.append(dict(path=str(p),size=s.st_size,mtime_ns=s.st_mtime_ns))
 sets=[]
 def add(name,kind,sel):
  assert sel and len(set((s['dataset'],s['sample']) for s in sel))==len(sel)
  sets.append(dict(id=name,kind=kind,samples=[{'source':s['dataset'],'sample':s['sample']} for s in sel],n_individuals=len(sel),role='primary',parent=name))
 six=read(B/'fsc_six_group_unpooled_20261114/design/six_samples.json')
 for g in six:add(g['name'],'six_group',[sample_index['hutchinson',s] for s in g['samples']])
 for label,taxon in [('north','gutN'),('coast','gutC'),('south','gutS')]:add(label+'_clade','three_clade',[s for s in samples if s['taxon']==taxon])
 add('guttatus_species','species',[s for s in samples if s['taxon'].startswith('gut')])
 for taxon in sorted({s['taxon'] for s in samples if not s['taxon'].startswith('gut')}):
  if taxon in ['northern_decorus','southern_decorus']:continue
  add(taxon+'_species','species',[s for s in samples if s['taxon']==taxon])
 add('decorus_species','species',[s for s in samples if s['taxon'] in ['northern_decorus','southern_decorus']])
 primary=list(sets);omissions=[]
 for x in primary:
  members=[sample_index[s['source'],s['sample']] for s in x['samples']];known=[s for s in members if s['population']]
  groups=collections.defaultdict(list)
  for s in known:groups[s['population']].append(s)
  # Do not relabel unknown sites as separate populations or silently drop them.
  if len(known)!=len(members) or len(groups)<4 or all(len(v)==1 for v in groups.values()):
   omissions.append(dict(dataset=x['id'],known=len(known),total=len(members),populations=len(groups),reason='incomplete_population_metadata_or_fewer_than_four_populations_or_identical_to_primary'));continue
  for draw in range(1,4):
   rng=np.random.default_rng(seed(f'{x["id"]}:balanced:{draw}'));ss=[v[int(rng.integers(len(v)))] for k,v in sorted(groups.items())]
   sets.append(dict(id=f'{x["id"]}_balanced{draw}',kind=x['kind'],samples=[dict(source=s['dataset'],sample=s['sample']) for s in ss],n_individuals=len(ss),role='population_balanced',parent=x['id'],draw=draw,sampling_seed=seed(f'{x["id"]}:balanced:{draw}')))
 # Northern and southern decorus remain explicitly separate sampling sensitivities.
 for taxon in ['northern_decorus','southern_decorus']:
  ss=[s for s in samples if s['taxon']==taxon];add(taxon,'species_subgroup',ss);sets[-1].update(role='structure_subgroup',parent='decorus_species')
 tsv(R/'design/sample_population_assignments.tsv',samples);tsv(R/'design/balanced_sampling_omissions.tsv',omissions)
 write(R/'design/datasets.json',sets);write(R/'design/sources.json',sourceinfo)
 # Reuse audited annotation; intersect the same reference SNPable mask. No absent VCF base becomes invariant.
 bad=collections.defaultdict(list)
 mask=B/'smcpp_runs/smcpp_final/mask/Mimulus_guttatus_var_IM62_v3.snpable_k80.missing.sorted.merged.bed.gz'
 with gzip.open(mask,'rt') as f:
  for line in f:
   z=line.split();bad[z[0]].append((int(z[1]),int(z[2])))
 shards=read(B/'fsc_six_group_unpooled_20261114/design/shards.json');chroms=[];tasks=[]
 for shard in shards:
  for c in shard:
   cp=B/f'diversity_4fold_callable_no_maf_662/annotation_derived_4fold/by_chr/{c["chrom"]}.fourfold.degeneracy_col5eq4.bed'
   if not cp.exists():continue
   pos=np.loadtxt(cp,usecols=1,dtype=np.int32,ndmin=1);before=len(pos)
   keep=np.ones(len(pos),bool)
   for lo,hi in bad[c['chrom']]:
    a,b=np.searchsorted(pos,[lo,hi]);keep[a:b]=False
   pos=pos[keep]
   bed=R/f'design/masks/{c["chrom"]}.bed';bed.parent.mkdir(exist_ok=True)
   with bed.open('w') as f:
    for p in pos:f.write(f'{c["chrom"]}\t{p}\t{p+1}\n')
   chroms.append(dict(c,positions=before,retained=len(pos),bed=str(bed)))
   for d in SOURCES:tasks.append(dict(id=len(tasks)+1,source=d,chrom=c['chrom'],length=c['length'],bed=str(bed)))
 write(R/'design/chromosomes.json',chroms);write(R/'design/extract_tasks.json',tasks)
 write(R/'design/contract.json',dict(scope=['six_focal_groups','three_full_clades','eligible_species'],primary_datasets=len(primary),samples_by_source={d:len(v) for d,v in source_samples.items()},mu=1.5e-8,generation_years=1,year_scale_for_other_species_is_common_assumption=True,software='author Stairway Plot 2 v2.2',ninput=200,pct_training=.67,dimension_factor=2000,theta_upper_bound=.2,folded=True,projection_cap=80,projection_candidates='even q up to 20 then30,40,60,80,limited_by_actual_sample_size',projection_choice='largest q retaining>=80%of callable sites at lowest eligible q',missingness='at least80%complete diploid individuals within each dataset and enough called chromosomes for projection',singletons='included primary;excluded sensitivity for primary datasets',projection_sensitivity='next smaller available candidate for primary datasets',balanced_sampling='3 frozen one-diploid-per-documented-population draws;no invented population labels;skip if metadata incomplete',explicit_invariants=True,no_MAF_or_LD_pruning=True,source_rules={'hutchinson':'SNPQUAL30;INFO_DP/original943samplecount 5..20;GT DP>=3;partialdiploidmissing','lab':'GT DP>=3;upstream variantGQ20 retained;INFO_DP/original335samplecount .5..2 times chromosomefourfoldmedian'},raw_source_reason='fresh group-specific callable fourfold exposure;no requirement that unrelated taxa are callable',source_masks='audited IM62annotation fourfold intersect referenceSNPablek80',structure_caution='pooled estimates are panmictic approximations;bands are author pseudoCI,not structure-corrected demographic CI',resource_recovery='same cases and native seeds preserved;increase time on timeout,memory and Javaheap on OOM;no artificial array cap',sources=['https://doi.org/10.1186/s13059-020-02196-9','https://doi.org/10.1038/s41467-024-52612-y','https://doi.org/10.1534/genetics.120.303143','https://github.com/xiaoming-liu/stairway-plot-v2']))
 for p in [registry,B/'metadata/939_with_population_names_with_adaptive_5_zone.reclassified.corrected_guttatus662.csv',B/'metadata/non_guttatus_110_coordinates_20261114.tsv',mask]:
  s=p.stat();identity.append(dict(path=str(p),size=s.st_size,mtime_ns=s.st_mtime_ns))
 write(R/'design/input_identity.json',identity)
 write(R/'design/prepared.json',dict(primary_datasets=len(primary),sampling_datasets=len(sets),extract_jobs=len(tasks),clade_sizes={x['id']:x['n_individuals'] for x in primary if x['kind']=='three_clade'}))
 print(read(R/'design/prepared.json'))
if __name__=='__main__':main()
