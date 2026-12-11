#!/usr/bin/env python3
"""Rebuild Porch orthology, re-align random complete-species genes, launch 3 MSC chains.

Reference-projected Porch proteins are explicitly not an independent copy-number
assembly. No missing base is replaced by a reference allele.
"""
from pathlib import Path
import bisect,collections,csv,gzip,hashlib,importlib.util,json,math,os,shutil,subprocess,sys,time
from urllib.parse import unquote
from Bio import SeqIO
from Bio.Seq import Seq

BASE=Path(os.environ.get('CH4_BASE',Path.cwd())).resolve()
PARENT=BASE/'phylogeny_dating/recent_guttatus_coalescent_20261023'
ROOT=PARENT/'starbeast3_random500_porch'
OLD=PARENT/'all_genes_full_CDS'
MULTI=PARENT/'multireference'
NORM=BASE/'phylogeny_dating/ortholog_calibrated_20261023'
PY=PARENT/'software/whatshap_env/bin/python'
SCRIPT=ROOT/'software/878_porch_orthology_starbeast_pipeline.py'
TAXON='Mimulus_guttatus_IM62'
PORCH='Porch_reference_projected'

def write(p,x):
 p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(x,indent=2)+'\n');t.replace(p)
def table(p,rr):
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rr[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rr)
def module(path,name):
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
def submit(label,mode,dep=None,array=None,cpus=2,mem=16,hours=24,modules=''):
 path=ROOT/'software'/f'{label}.sbatch'
 path.write_text(f'''#!/usr/bin/env bash
#SBATCH --job-name=mim_porch_{label}
#SBATCH --partition=day,ycga
#SBATCH --time={hours:02d}:00:00
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem={mem}G
set -euo pipefail
cd {BASE}
module purge
{modules}
export CH4_BASE={BASE}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
{PY} -I -B {SCRIPT} {mode}
''')
 subprocess.run(['bash','-n',str(path)],check=True)
 cmd=['sbatch','--parsable','--output='+str(ROOT/'logs'/f'{label}_%A_%a.out'),'--error='+str(ROOT/'logs'/f'{label}_%A_%a.err')]
 if dep:cmd+=['--dependency=afterok:'+str(dep)]
 if array:cmd+=['--array='+array]
 job=subprocess.check_output(cmd+[str(path)],text=True).strip().split(';')[0]
 with (ROOT/'design/jobs.jsonl').open('a') as f:f.write(json.dumps(dict(job=job,label=label,mode=mode,dependency=dep,array=array,cpus=cpus,memory_GB=mem,time=time.time()))+'\n')
 return job

def setup():
 assert not (ROOT/'design/submission.json').exists(),'Porch rebuild already submitted'
 for name in ['design','software','logs','proteomes','alignments','unaligned','sequences','results','BEAST','engine_check','porch_calls/design','porch_calls/calls/Porch','porch_calls/sequences']:(ROOT/name).mkdir(parents=True,exist_ok=True)
 source_samples=list(csv.DictReader((OLD/'design/samples.tsv').open(),delimiter='\t'))
 samples=[r for r in source_samples if r['species_label']=='guttatus'];assert len(samples)==111
 porch=dict(samples[0]);porch.update(task_id='112',sequence_id='Porch',sample_id='Porch',species_label='PORCH',population_group='PORCH',broad_clade='',PopCode='Porch',bam_path=str(BASE/'iqtree_ortholog_validation/porch_alignment/Porch_clean_q20_sorted_dedup_abra2.bam'),bai_path=str(BASE/'iqtree_ortholog_validation/porch_alignment/Porch_clean_q20_sorted_dedup_abra2.bam.bai'),reference_assignment_source='Existing Porch BAM, BWA MEM to IM62; no reference filling')
 assert Path(porch['bam_path']).is_file() and Path(porch['bai_path']).is_file()
 samples.append(porch);table(ROOT/'design/samples.tsv',samples);table(ROOT/'porch_calls/design/samples.tsv',samples)
 table(ROOT/'design/excluded_samples.tsv',[r for r in source_samples if r['species_label']!='guttatus'])
 refs=json.loads((MULTI/'design/reference_manifest.json').read_text());ref=next(r for r in refs if r['reference_id']==TAXON)
 mapping={r['normalized_id']:r for r in csv.DictReader((NORM/'design/normalized_gene_map.tsv').open(),delimiter='\t') if r['taxon_id']==TAXON}
 genome={r.id:str(r.seq).upper() for r in SeqIO.parse(ref['genome'],'fasta')}
 coding={r.id:str(r.seq).upper() for r in SeqIO.parse(MULTI/'cds'/(TAXON+'.cds.fa'),'fasta')}
 exons=collections.defaultdict(list);aliases={}
 with gzip.open(ref['gff'],'rt') as f:
  for line in f:
   if line.startswith('##FASTA'):break
   if line.startswith('#') or not line.strip():continue
   c=line.rstrip().split('\t');a={k:unquote(v) for k,v in (z.split('=',1) for z in c[8].rstrip(';').split(';') if '=' in z)}
   if c[2]=='mRNA' and 'Name' in a:aliases[a['Name']]=a['ID']
   if c[2]=='CDS':
    for key in a.get('Parent','').split(','):
     if key:exons[key].append([c[0],int(c[3]),int(c[4]),c[6]])
 loci=[];bed=[];reject=collections.Counter()
 for key,meta in sorted(mapping.items()):
  xx=exons.get(aliases.get(meta['cds_id'],meta['cds_id']),[])
  if not xx or len({x[0] for x in xx})!=1 or len({x[3] for x in xx})!=1 or any(x[0] not in genome or not x[0].startswith('Chr_') for x in xx):reject['no_unique_main_genome_coordinates']+=1;continue
  xx=sorted([x[:] for x in xx],key=lambda x:x[1],reverse=xx[0][3]=='-')
  seq=''.join(genome[c][s-1:e] if st=='+' else str(Seq(genome[c][s-1:e]).reverse_complement()) for c,s,e,st in xx)
  if seq.endswith(('TAA','TGA','TAG')):
   seq=seq[:-3];remaining=3
   while remaining:
    c,s,e,st=xx[-1];n=min(remaining,e-s+1);remaining-=n
    if n==e-s+1:xx.pop()
    elif st=='+':xx[-1][2]-=n
    else:xx[-1][1]+=n
  if seq!=coding[key] or len(seq)%3:reject['CDS_coordinate_mismatch']+=1;continue
  offset=0;coded=[]
  for c,s,e,st in xx:
   coded.append(dict(chrom=c,start_1based=s,end_1based=e,strand=st,CDS_offset=offset));offset+=e-s+1;bed.append((c,s-1,e))
  assert offset==len(seq)
  loci.append(dict(locus_id=key,reference_gene=meta['gene_id'],reference_transcript=meta['cds_id'],length=len(seq),strand=xx[0][3],chrom=xx[0][0],exons=coded))
 assert len(loci)>20000,len(loci)
 merged=[]
 for c,s,e in sorted(set(bed)):
  if merged and merged[-1][0]==c and s<=merged[-1][2]:merged[-1]=(c,merged[-1][1],max(e,merged[-1][2]))
  else:merged.append((c,s,e))
 (ROOT/'porch_calls/design/full_gene_regions.bed').write_text(''.join(f'{c}\t{s}\t{e}\n' for c,s,e in merged))
 write(ROOT/'porch_calls/design/full_gene_panel.json',dict(loci=loci,all_IM62_primary_models_before_single_copy_filter=True,coordinate_rejections=dict(reject)))
 for ref in refs:
  dest=ROOT/'proteomes'/(ref['reference_id']+'.fa')
  if not dest.exists():dest.symlink_to(MULTI/'proteomes'/dest.name)
 trimal=ROOT/'software/trimal_source/source';trimal.mkdir(parents=True,exist_ok=True)
 (trimal/'trimal').symlink_to(OLD/'software/trimal_source/source/trimal')
 write(ROOT/'design/calibration_decision.json',dict(Porch_species_identity='not verified in available sample records',published_Porch_root_calibration=None,root_age_prior=None,retired_calibrations_Ma=[.674,.382],reason='Previous calibrated descendant sets absent; do not transfer their ages to Porch',mutation_rate_per_site_per_generation=1.5e-8,generation_years=1,clock_prior_median_per_site_per_Ma=.015,clock_prior_log_SD=1.0,age_calibration_required_to_proceed=False))
 write(ROOT/'design/rebuild_design.json',dict(samples=112,guttatus_individuals=111,guttatus_operational_groups=23,outgroup='Porch',excluded_species=['MINOR','CAESPITOSA','NAS','TILI'],genes=500,selection='First500 passing genes in a fixed SHA256 random ordering of fresh strict single-copy orthogroups; extend candidate batches until500 pass',occupancy='At least one usable individual per sampled species per gene, per user clarification; missing individuals within species allowed',alignment='Fresh MAFFT protein alignment then trimAl automated1, backtranslated full codons',mapping_reference='IM62, as previously requested',orthofinder='Fresh5-proteome run: IM62,CCC52,LVR,SF and observed Porch reference-projected protein consensus',orthology_limitation='Reference annotations establish single-copy status in4 reference assemblies. Read-derived Porch protein projections cannot independently establish genomic copy number or detect copies absent from reference.',Porch_calling=dict(min_MAPQ=30,min_baseQ=20,min_depth=5,min_confidence=20,min_heterozygous_AD=2,max_depth='2.5x median positive coding depth',missing='N, never reference-filled'),chains=3,CPUs_per_chain=32,secondary_age_calibrations=0))
 for n in ['878_porch_orthology_starbeast_pipeline.py','848_prepare_starbeast500.py']:
  shutil.copy2(BASE/'scripts'/n,ROOT/'software'/n)
 source=(BASE/'scripts/849_starbeast500_workflow.py').read_text().replace('starbeast3_random500_minor_caespitosa','starbeast3_random500_porch').replace('849_starbeast500_workflow.py','879_porch_starbeast_workflow.py').replace('mim_SB3_500_','mim_SB3_porch500_').replace("ROOT/'design/submission.json'","ROOT/'design/chain_submission.json'")
 (BASE/'scripts/879_porch_starbeast_workflow.py').write_text(source);(ROOT/'software/879_porch_starbeast_workflow.py').write_text(source)
 j=submit('call_Porch','call',modules='module load BCFtools/1.21-GCC-13.3.0',mem=16)
 k=submit('orthofinder','orthology',dep=j,cpus=32,mem=64,modules='module load OrthoFinder/2.5.4-foss-2020b')
 a=submit('catalogue','catalogue',dep=k,mem=16)
 write(ROOT/'design/submission.json',dict(Porch_calling=j,fresh_OrthoFinder=k,catalogue_and_automatic_alignment=a,three_chain_StarBEAST3_after_500_pass=True));print(j,k,a,flush=True)
 write(PARENT/'current_phylogeny.json',dict(active_directory=str(ROOT),method='StarBEAST3',genes=500,samples=112,outgroup='Porch',chains=3,CPUs_per_chain=32,state='Porch_reconstruction_and_fresh_orthology_submitted',previous_phylogeny_cancelled=['14074198','14074199'],results_final=False))

def call():
 import pysam
 root=ROOT/'porch_calls';row=list(csv.DictReader((root/'design/samples.tsv').open(),delimiter='\t'))[-1];folder=root/'calls/Porch';bcf=folder/'all_sites.bcf'
 if not bcf.with_suffix('.bcf.csi').exists():
  tmp=folder/'all_sites.tmp.bcf';err=(folder/'calling.stderr').open('w')
  cmd=['bcftools','mpileup','-Ou','-f',str(MULTI/'mapping_references/Mimulus_guttatus_IM62/genome.fa'),'-R',str(root/'design/full_gene_regions.bed'),'-q','30','-Q','20','-d','10000','-a','FORMAT/DP,FORMAT/AD',row['bam_path']]
  a=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=err)
  b=subprocess.run(['bcftools','call','-m','-P','.01','-f','GQ','-Ob','-o',str(tmp)],stdin=a.stdout,stderr=err);a.stdout.close();ac=a.wait();err.close()
  assert b.returncode==0 and ac==0,(ac,b.returncode)
  tmp.replace(bcf);subprocess.run(['bcftools','index',str(bcf)],check=True)
 depth=collections.Counter()
 with pysam.VariantFile(str(bcf)) as f:
  assert list(f.header.samples)==['Porch'],list(f.header.samples)
  for r in f:
   dp=next(iter(r.samples.values())).get('DP') or 0
   if dp>0:depth[dp]+=1
 n=sum(depth.values());assert n>0,'No observed coding depth for Porch'
 def quantile(k):
  total=0
  for dp,count in sorted(depth.items()):
   total+=count
   if total>k:return dp
 median=(quantile((n-1)//2)+quantile(n//2))/2
 cap=2.5*median;assert cap>=5,dict(median=median,maximum_depth=cap)
 write(folder/'ortholog_sequences.json',dict(maximum_depth=cap,median_positive_coding_depth=median,positive_depth_positions=n,depth_counts=dict(depth),source='Porch coding all-sites BCF; no variant-only depth ascertainment'))
 m=module(ROOT/'software/716_export_full_gene_sample.py','export_porch');m.ROOT=root;m.MULTI=root;sys.argv=[str(SCRIPT),'112'];m.main()
 write(ROOT/'results/Porch_CDS_complete.json',dict(state='complete',positive_depth_positions=n,median_depth=median,maximum_depth=cap,CDS_sequences=str(root/'sequences/Porch.fa.gz')))

def resume():
 verification=json.loads((ROOT/'design/Porch_WGS_read_verification.json').read_text())
 assert verification['state']=='verified' and all(r['match'] for r in verification['files'])
 prior=ROOT/'design/submission.json'
 if prior.exists():
  old=json.loads(prior.read_text())
  previous={str(old[k]) for k in ['Porch_calling','fresh_OrthoFinder','catalogue_and_automatic_alignment']}
  queue=subprocess.check_output(['squeue','-u','ps2327','-h','-o','%A|%T'],text=True)
  states=[line for line in queue.splitlines() if line.split('|')[0] in previous]
  assert not states,('Earlier Porch pipeline still active',states)
  shutil.copy2(prior,ROOT/'design/submission_before_WGS_clarification.json')
 for n in ['878_porch_orthology_starbeast_pipeline.py','848_prepare_starbeast500.py','879_porch_starbeast_workflow.py']:
  shutil.copy2(BASE/'scripts'/n,ROOT/'software'/n)
 j=submit('call_Porch_WGS','call',modules='module load BCFtools/1.21-GCC-13.3.0',mem=16)
 k=submit('orthofinder_WGS','orthology',dep=j,cpus=32,mem=64,modules='module load OrthoFinder/2.5.4-foss-2020b')
 a=submit('catalogue_WGS','catalogue',dep=k,mem=16)
 write(prior,dict(Porch_calling=j,fresh_OrthoFinder=k,catalogue_and_automatic_alignment=a,three_chain_StarBEAST3_after_500_pass=True,source='Verified complete paired WGS FASTQ files already in shared storage; reuse the existing IM62 alignment',assembly_not_required=True))
 write(ROOT/'results/workflow_status.json',dict(state='Porch_WGS_pipeline_resumed',Porch_calling=j,fresh_OrthoFinder=k,catalogue=a,automatic_three_chain_launch=True))
 write(PARENT/'current_phylogeny.json',dict(active_directory=str(ROOT),state='Porch_WGS_calling_and_fresh_orthology_submitted',method='StarBEAST3',target_genes=500,samples=112,outgroup='Porch: Erythranthe glabrata',chains=3,CPUs_per_chain=32,read_verification=str(ROOT/'design/Porch_WGS_read_verification.json'),jobs=dict(calling=j,orthology=k,catalogue=a),results_final=False))
 print(j,k,a,flush=True)

def orthology():
 root=ROOT/'porch_calls';panel=json.loads((root/'design/full_gene_panel.json').read_text())['loci'];meta={g['locus_id']:g for g in panel};rows=[];reject=collections.Counter()
 with gzip.open(root/'sequences/Porch.fa.gz','rt') as f, (ROOT/'proteomes'/(PORCH+'.fa')).open('w') as out,(ROOT/'porch_calls/Porch.observed.cds.fa').open('w') as cds:
  for rec in SeqIO.parse(f,'fasta'):
   seq=str(rec.seq).upper()
   if seq.count('N')/len(seq)>.2:reject['more_than20percent_N']+=1;continue
   aa=str(Seq(seq).translate())
   if '*' in aa:reject['internal_stop']+=1;continue
   if aa.count('X')/len(aa)>.2 or len(aa)<50:reject['protein_missing_or_short']+=1;continue
   key='Porch__'+rec.id.split('__')[-1];out.write('>'+key+'\n'+aa+'\n');cds.write('>'+key+'\n'+seq+'\n')
   rows.append(dict(protein_id=key,IM62_normalized_gene=rec.id,reference_gene=meta[rec.id]['reference_gene'],usable_CDS_fraction=1-seq.count('N')/len(seq),protein_length=len(aa)))
 assert len(rows)>=500,dict(usable=len(rows),rejected=dict(reject))
 table(ROOT/'design/Porch_protein_projection.tsv',rows);write(ROOT/'results/Porch_proteome_QC.json',dict(retained=len(rows),rejected=dict(reject),genomic_copy_number_independently_verified=False,only_observed_bases=True))
 results=list((ROOT/'proteomes/OrthoFinder').glob('Results_porch_rebuild*')) if (ROOT/'proteomes/OrthoFinder').exists() else []
 if not results:
  subprocess.run(['orthofinder','-f',str(ROOT/'proteomes'),'-t',os.environ.get('SLURM_CPUS_PER_TASK','32'),'-a',os.environ.get('SLURM_CPUS_PER_TASK','32'),'-n','porch_rebuild'],check=True)
 else:assert len(results)==1 and (results[0]/'Orthogroups/Orthogroups.tsv').exists(),'Incomplete OrthoFinder result needs explicit resume'

def catalogue():
 results=[p for p in (ROOT/'proteomes/OrthoFinder').glob('Results_porch_rebuild*') if (p/'Orthogroups/Orthogroups_SingleCopyOrthologues.txt').exists()];assert len(results)==1,results
 result=results[0];single=set((result/'Orthogroups/Orthogroups_SingleCopyOrthologues.txt').read_text().split())
 oldpanel=json.loads((OLD/'design/full_gene_panel.json').read_text())['loci'];old={g['orthogroup_genes'][TAXON].strip():g for g in oldpanel}
 porch={r['protein_id']:r for r in csv.DictReader((ROOT/'design/Porch_protein_projection.tsv').open(),delimiter='\t')};pool=[];reject=collections.Counter()
 for r in csv.DictReader((result/'Orthogroups/Orthogroups.tsv').open(),delimiter='\t'):
  if r['Orthogroup'] not in single:continue
  key=r[TAXON].strip();pk=r[PORCH].strip()
  assert all(v.strip() and ',' not in v for k,v in r.items() if k!='Orthogroup'),r
  if key not in old:reject['no_existing_guttatus_full_CDS_export']+=1;continue
  if porch[pk]['IM62_normalized_gene']!=key:reject['Porch_reference_projection_orthology_discordance']+=1;continue
  g=old[key];pool.append(dict(gene=r['Orthogroup'],locus_id=r['Orthogroup'],source_locus_id=g['locus_id'],reference_gene=g['reference_gene'],reference_transcript=g['reference_transcript'],length=g['length'],chrom=g['chrom'],exons=g['exons'],strand=g['strand'],IM62_normalized_gene=key,Porch_protein=pk))
 pool.sort(key=lambda r:hashlib.sha256(('porch-random500-20261026:'+r['reference_gene']).encode()).hexdigest())
 assert len(pool)>=500,dict(eligible=len(pool),rejections=dict(reject))
 write(ROOT/'design/eligible_gene_pool.json',dict(loci=pool,strict_single_copy_orthogroups=len(single),OrthoFinder_result=str(result),prealignment_eligible=len(pool),rejections=dict(reject),rank_rule='SHA256(porch-random500-20261026:reference_gene); no variation, topology, clock or age criterion'))
 extend_candidates(0)

def extend_candidates(previous):
 pool=json.loads((ROOT/'design/eligible_gene_pool.json').read_text())['loci'];n=min(previous+1000,len(pool));assert n>previous,'Fewer500 passing genes in complete eligible pool'
 chosen=pool[:n];fresh=chosen[previous:];texts={g['gene']:[] for g in fresh};byold={g['source_locus_id']:g for g in fresh};byref={g['IM62_normalized_gene']:g for g in fresh}
 samples=list(csv.DictReader((ROOT/'design/samples.tsv').open(),delimiter='\t'))
 for s in samples:
  path=ROOT/'porch_calls/sequences/Porch.fa.gz' if s['sequence_id']=='Porch' else OLD/'sequences'/(s['sequence_id']+'.fa.gz')
  with gzip.open(path,'rt') as f:
   for rec in SeqIO.parse(f,'fasta'):
    g=(byref if s['sequence_id']=='Porch' else byold).get(rec.id)
    if g is None:continue
    seq=str(rec.seq).upper()
    if seq.count('N')/len(seq)<=.2:texts[g['gene']].append('>'+s['sequence_id']+'\n'+seq+'\n')
 for g in fresh:(ROOT/'unaligned'/(g['gene']+'.fa')).write_text(''.join(texts[g['gene']]))
 write(ROOT/'design/full_gene_panel.json',dict(loci=chosen,candidates=n,all_coding_positions=True))
 start=previous//100+1;end=math.ceil(n/100)
 j=submit('align_candidates_'+str(n),'align',array=f'{start}-{end}',cpus=2,mem=8,modules='module load MAFFT/7.526-GCC-13.3.0-with-extensions')
 k=submit('select500_'+str(n),'select',dep=j,mem=16)
 write(ROOT/'design/alignment_submission.json',dict(candidates=n,alignment=j,selection_and_StarBEAST_launcher=k,random_rank_preserved=True));print(j,k,flush=True)

def align():
 m=module(ROOT/'software/718_full_gene_alignment.py','align_porch');m.ROOT=ROOT;m.align(int(os.environ['SLURM_ARRAY_TASK_ID']))

def select():
 panel=json.loads((ROOT/'design/full_gene_panel.json').read_text())['loci'];passed=[];rejected=collections.Counter()
 for g in panel:
  q=ROOT/'alignments'/g['gene']/'qc.json';assert q.exists(),f'Missing alignment QC: {q}'
  d=json.loads(q.read_text())
  if d['retained']:passed.append(g)
  else:rejected[d.get('reason','unspecified')]+=1
 write(ROOT/'results/candidate_alignment_QC.json',dict(candidates=len(panel),passing=len(passed),rejections=dict(rejected)))
 if len(passed)<500:extend_candidates(len(panel));return
 selected=passed[:500];selected.sort(key=lambda r:(r['chrom'],r['exons'][0]['start_1based']));rows=[];seen=set();samples=list(csv.DictReader((ROOT/'design/samples.tsv').open(),delimiter='\t'));sp={s['sequence_id']:s['species_label'] for s in samples}
 for g in selected:
  recs=list(SeqIO.parse(ROOT/'alignments'/g['gene']/'coding_trimmed.fa','fasta'));assert {sp[r.id] for r in recs}=={'guttatus','PORCH'}
  n={len(r) for r in recs};assert len(n)==1;size=n.pop();assert size>=150 and size%3==0;seen.update(r.id for r in recs)
  rows.append(dict(gene=g['gene'],reference_gene=g['reference_gene'],chrom=g['chrom'],start_1based=min(e['start_1based'] for e in g['exons']),end_1based=max(e['end_1based'] for e in g['exons']),length_bp=size,usable_individuals=len(recs)))
 assert seen==set(sp),dict(samples_absent_all_selected_genes=sorted(set(sp)-seen))
 table(ROOT/'design/retained_genes.tsv',rows)
 m=module(ROOT/'software/848_prepare_starbeast500.py','builder_porch');m.SOURCE=ROOT;m.ROOT=ROOT;m.BASE=BASE;m.PARENT=PARENT;m.SOFT=PARENT/'software';m.TEMPLATE=m.SOFT/'canid_relaxed_clock_estimated.xml'
 cal=json.loads((ROOT/'design/calibration_decision.json').read_text()).get('root_age_prior')
 for name,genes in [('engine_check',rows[:2]),('BEAST',rows)]:m.build(ROOT/name/'model.xml',genes,samples,check=name=='engine_check',outgroups=['PORCH'],root_age_prior=cal)
 design=json.loads((ROOT/'design/rebuild_design.json').read_text());design.update(engine='BEAST2.7.8 + StarBEAST3 1.2.1',alignment_sites=sum(int(r['length_bp']) for r in rows),fresh_OrthoFinder=True,fresh_MAFFT_trimAl=True,root_age_prior=cal,mutation_rate_reference=1.5e-8,generation_years=1,clock='Species-branch relaxed clock; locus relative rates; global median0.015/site/Ma logSD1',site_model='Independent HKY+Gamma4 per full gene, IUPAC ambiguity likelihoods',topology='23 operational guttatus groups constrained monophyletic relative to Porch; within-guttatus topology estimated; gene trees unconstrained',gene_selection='First500 post-trimming passing genes in random SHA256 ranking; no missing sampled species at any retained gene',limitations=['Read-derived Porch proteome does not independently establish copy number','Standard MSC omits migration and treats each full gene as one genealogy','IUPAC consensus is not a pair of phased haplotypes','Without a verified secondary calibration, absolute ages are conditional on a coding-rate prior centered on the project mutation-rate reference'])
 write(ROOT/'design/settings.json',design);write(ROOT/'results/final_gene_counts.json',dict(retained_genes=500,samples=112,operational_groups=24,full_CDS_bp=design['alignment_sites'],sampled_species_present_every_gene=True,candidate_QC=json.loads((ROOT/'results/candidate_alignment_QC.json').read_text())))
 workflow=module(ROOT/'software/879_porch_starbeast_workflow.py','run_porch');workflow.prepare()
 write(ROOT/'results/workflow_status.json',dict(state='500_gene_XML_complete_engine_check_queued',automatic_three_chain_launch=True))

if __name__=='__main__':
 if (ROOT/'design/USER_STOPPED.json').exists():raise SystemExit('Stopped by user')
 if (ROOT/'design/assembly_request_hold.json').exists():raise SystemExit('Complete-genome request pending; resolve assembly source before restarting this prepared BAM-based pipeline')
 if sys.argv[1]=='setup':
  # Freeze the unchanged, verified sequence/export implementations in this run.
  (ROOT/'software').mkdir(parents=True,exist_ok=True)
  for name in ['716_export_full_gene_sample.py','718_full_gene_alignment.py']:shutil.copy2(BASE/'scripts'/name,ROOT/'software'/name)
 globals()[sys.argv[1]]()
