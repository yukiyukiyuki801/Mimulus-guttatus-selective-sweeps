#!/usr/bin/env python3
"""Durable focal-population CLUES2 analysis of frozen northern FST markers."""
from pathlib import Path
import collections,csv,fcntl,gzip,hashlib,importlib.util,json,os,re,runpy,shutil,subprocess,sys,time,traceback
import numpy as np

B=Path(__file__).resolve().parents[1]
ROOT=B/'selection_scans/clues2_north_fst_trajectories_20261107'
AGE=B/'selection_scans/relate_north_current_windows_20261107'
SELF=Path(__file__).resolve()
PY=B/'tools/clues2_env/bin/python'
RELATE=B/'tools/relate/relate_v1.2.4_x86_64_static'
CLUES=B/'tools/CLUES2'
ACTIVE={'RUNNING','PENDING','COMPLETING','CONFIGURING','SUSPENDED','REQUEUED','RESIZING'}

def read(p):return json.loads(Path(p).read_text())
def write(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);q=p.with_name(p.name+f'.{os.getpid()}.tmp');q.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n');q.replace(p)
def append(p,x):
 with p.open('a') as f:f.write(json.dumps(x,allow_nan=False)+'\n')
def tsv(p):return list(csv.DictReader(Path(p).open(),delimiter='\t'))
def table(p,rows):
 fields=list(dict.fromkeys(k for q in rows for k in q));p=Path(p)
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for q in iter(lambda:f.read(4*1024*1024),b''):h.update(q)
 return h.hexdigest()
def module(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);sys.modules[n]=m;s.loader.exec_module(m);return m
def textfile(p):
 p=Path(p)
 return p if p.exists() else Path(str(p)+'.gz')
def op(p):return gzip.open(p,'rt') if str(p).endswith('.gz') else Path(p).open()
def config():return read(ROOT/'design/contract.json')
def case(i):return read(ROOT/'design/fit_cases.json')[i-1]
def target(i):return ['anc','der'][i-1]
def verify():
 for p,h in read(ROOT/'design/source_hashes.json').items():assert digest(p)==h,('Frozen source changed',p)
def run(cmd,cwd,log):
 with Path(log).open('a') as f:
  f.write(json.dumps(list(map(str,cmd)))+'\n');f.flush()
  subprocess.run(list(map(str,cmd)),cwd=cwd,stdout=f,stderr=subprocess.STDOUT,check=True)

def prepare():
 if (ROOT/'design/prepared.json').exists():return
 for d in ['design','software','jobs','logs','raw','coalescence','runs','results','figures']:(ROOT/d).mkdir(parents=True,exist_ok=True)
 ac=read(AGE/'design/contract.json');allrows=tsv(AGE/'results/fst_marker_split_assignments.tsv');cases=[];manifest=[];cache={}
 for original in allrows:
  q=dict(original);has_age=q.get('has_usable_mutation_age')=='True'
  p=float(q['target_derived_frequency']) if q.get('target_derived_frequency') else None
  eligible=has_age and p is not None and 0<p<1
  reason='eligible' if eligible else 'no_usable_polarized_marker_date' if not has_age else 'derived_allele_absent_in_focal_group' if p==0 else 'derived_allele_fixed_in_focal_group'
  q.update(CLUES_eligible=eligible,CLUES_eligibility_reason=reason,CLUES_fit_id='')
  if eligible:
   key=(q['chrom'],(int(q['position1'])-1)//1000000)
   if key not in cache:
    cache.clear()
    with np.load(AGE/'inputs'/q['chrom']/f'block_{key[1]:03d}.npz') as z:cache[key]=(z['positions'].copy(),z['haplotypes'].copy())
   positions,haplotypes=cache[key];j=int(np.searchsorted(positions,int(q['position1'])-1));assert positions[j]==int(q['position1'])-1
   h=haplotypes[j,:36] if q['target']=='anc' else haplotypes[j,36:]
   q.update(CLUES_fit_id=len(cases)+1,phase_derived_copies=int(h.sum()),phase_haplotypes=len(h),phase_frequency=float(h.mean()),observed_frequency=p)
   assert 0<q['phase_frequency']<1
   c=dict(q);c['fit_id']=len(cases)+1;c['seed']=(2026110707+int(q['position1'])+int(q['chrom'].split('_')[-1])*1000003+(0 if q['target']=='anc' else 71))%2147483646+1
   cases.append(c)
  manifest.append(q)
 assert len(manifest)==1213 and len(cases)==347
 assert len({(q['target'],q['chrom'],q['position1'],q['dated_derived_base']) for q in cases})==len(cases)
 table(ROOT/'design/all_window_manifest.tsv',manifest);write(ROOT/'design/all_window_manifest.json',manifest);write(ROOT/'design/fit_cases.json',cases)
 labels='sample population group sex\n'+''.join(f'{name} North{t.capitalize()} North{t.capitalize()} NA\n' for t in ['anc','der'] for name in ac['groups'][t])
 (ROOT/'design/north_groups.poplabels').write_text(labels)
 for t in ['anc','der']:(ROOT/'raw'/t).mkdir(exist_ok=True);(ROOT/'coalescence'/t).mkdir(exist_ok=True)
 cfg=dict(authority='User7November:reconstruct derived-allele trajectories at northern FST markers and compare hard/soft on one figure',
  groups=ac['groups'],candidate_windows=1213,dated_FST_markers=625,eligible_focal_segregating=347,
  marker='Frozen highest-Hudson-FST markers; no additional diPloSHIC score cutoff; no new SNP selection',
  polarized_allele='Porch-polarized derived nucleotide, never a major-allele complement',
  background='Extract focal subtrees from current whole-chromosome 92-haplotype Relate genealogy; reestimate focal coalescence rates and branch lengths separately genomewide',
  callable_distances='Original joint-callable polarized-base mask retained; distances recomputed after focal subtree extraction',
  mu=1.5e-8,generation_years=1,recombination_rate=4e-8,
  coalescence_iterations=10,coalescence_bins='2,8,0.2',coalescence_CPUs=32,coalescence_informative_tree_filter='Author default0.5 during background fitting; final branch reestimation retains input focal trees',
  horizon_generations=10000,frequency_grid=450,dominance=.5,s_max=.1,selection_epochs=1,selection_integration_points=10,selection_CI=.95,
  sampled_trees=200,burnin=100,thin=5,retained_trees=20,
  time_scope='Recent10000-generation trajectories; not full mutation lifetime or an origin test against207k split. Physical generations, no SLiM Q scaling.',
  fixed_absent='Require observed and phased0<p<1; no epsilon substitution, frequency reversal or new minimum frequency cutoff',
  singleton_compatibility='Minimal converter singleton-MRCA and empty-event-row parser compatibility fixes; likelihood/HMM unchanged; analytical fixtures and author-input parsing parity required',
  migration='Ordinary single-population conditional likelihood; focal Ne is not an explicit migration, selfing or structured-selection model',
  plot='One four-panel R figure:ancestral/derived by all eligible/focal-enriched subset; thin posterior mean curves coloured hard/soft, descriptive class median and across-marker IQR',
  posterior='Retain compressed native frequency/posterior arrays and pointwise95% summaries; across-marker IQR is not posterior uncertainty',
  source_CLUES2_commit=subprocess.check_output(['git','-C',str(CLUES),'rev-parse','HEAD'],text=True).strip(),
  no_existing_Relate_or_classifier_changes=True,concurrency_cap=None,seed=2026110707)
 write(ROOT/'design/contract.json',cfg)
 shutil.copy2(B/'scripts/870_relate_to_clues_pandas_compat.py',ROOT/'software/relate_to_clues_compat.py')
 p=ROOT/'software/relate_to_clues_compat.py';s=p.read_text();old='    DERIVEDTMRCA = ""';assert s.count(old)==1
 s=s.replace(old,'    DERIVEDTMRCA = next((leaf for leaf in treee.get_terminals() if int(leaf.name) == IsDerivedIndices[0]), "") if len(IsDerivedIndices) == 1 else ""');p.write_text(s)
 s=(CLUES/'inference.py').read_text()
 changes={
  'ntot = len(Lines[0].split(",")) + len(Lines[1].split(","))':'ntot = len([x for x in Lines[0].strip().split(",") if x.strip()]) + len([x for x in Lines[1].strip().split(",") if x.strip()])',
  'der = Lines[2 * m].split(",")':'der = [x for x in Lines[2 * m].strip().split(",") if x.strip()]',
  'anc = Lines[2 * m + 1].split(",")':'anc = [x for x in Lines[2 * m + 1].strip().split(",") if x.strip()]'}
 for old,new in changes.items():assert s.count(old)==1;s=s.replace(old,new)
 (ROOT/'software/inference_io_compat.py').write_text(s)
 sources=[SELF,B/'scripts/20261106_resource_autorecovery.py',AGE/'design/contract.json',AGE/'design/windows.json',AGE/'results/candidate_mutation_ages.tsv',AGE/'results/fst_marker_split_assignments.tsv',ROOT/'design/north_groups.poplabels',CLUES/'inference.py',CLUES/'hmm_utils.py',RELATE/'scripts/EstimatePopulationSize/EstimatePopulationSize.sh',RELATE/'scripts/SampleBranchLengths/SampleBranchLengths.sh',RELATE/'bin/RelateExtract',RELATE/'bin/RelateCoalescentRate',ROOT/'software/relate_to_clues_compat.py',ROOT/'software/inference_io_compat.py']
 sources += [ROOT/'software'/s for s in ['compatibility_checks.py','plot_trajectories.R','figure_qa.py','R_environment.sh','panel_layout.R','audit_figure_collisions_cairo.py']]
 write(ROOT/'design/source_hashes.json',{str(p):digest(p) for p in sources})
 write(ROOT/'design/prepared.json',dict(state='prepared',eligible=len(cases),all_observations=len(manifest)))

def subtree(i):
 t='anc' if i<=14 else 'der';ci=(i-1)%14+1;out=ROOT/'raw'/t/f'chr{ci}';out.mkdir(exist_ok=True)
 if (out/'completion.json').exists():return
 attempt=out/f'attempt_{os.environ.get("SLURM_JOB_ID",time.time_ns())}';attempt.mkdir(exist_ok=True);prefix=attempt/'trees'
 run([RELATE/'bin/RelateExtract','--mode','SubTreesForSubpopulation','--anc',textfile(AGE/'coalescence'/f'north_chr{ci}.anc'),'--mut',textfile(AGE/'coalescence'/f'north_chr{ci}.mut'),'--poplabels',ROOT/'design/north_groups.poplabels','--pop_of_interest','North'+t.capitalize(),'-o',prefix],attempt,attempt/'extract.log')
 c=config();names=[q.split()[0] for q in Path(str(prefix)+'.poplabels').read_text().splitlines()[1:]];assert names==c['groups'][t],names
 with op(textfile(Path(str(prefix)+'.anc'))) as f:n=int(next(f).split()[1])
 assert n==len(names)*2
 p=Path(str(prefix)+'.mut');rows=[]
 with p.open() as f:reader=csv.DictReader(f,delimiter=';');fields=reader.fieldnames[:11]+[''];rows=list(reader)
 positions=np.array([int(q['pos_of_snp'])-1 for q in rows]);assert len(positions)>0 and (np.diff(positions)>0).all()
 chrom=read(AGE/'design/chromosomes.json')[ci-1];L=int(chrom['chrom_len'])
 with np.load(AGE/'inputs'/chrom['chrom']/'original.npz') as z:mask=np.unpackbits(z['callable_packed'])[:L]
 cs=np.r_[np.uint32(0),np.cumsum(mask,dtype=np.uint32)];dist=np.diff(cs[np.r_[positions,L]]);assert (dist>0).all()
 for row,value in zip(rows,dist):row['dist']=str(int(value))
 # SubTrees adds optional empty context/population-frequency columns that the
 # downstream author parser cannot read. Retain the canonical 11 fields and
 # trailing delimiter; genotype carriers and mutation mappings are unchanged.
 with p.open('w') as f:w=csv.DictWriter(f,fieldnames=fields,delimiter=';',lineterminator='\n',extrasaction='ignore');w.writeheader();w.writerows(rows)
 Path(str(prefix)+'.dist').write_text('#pos dist\n'+''.join(f'{p+1} {int(d)}\n' for p,d in zip(positions,dist)))
 write(out/'completion.json',dict(state='complete',target=t,chrom=chrom['chrom'],prefix=str(prefix),haplotypes=n,retained_SNPs=len(rows),callable_bp_full_mask=int(mask.sum()),callable_bp_after_first_retained_SNP=int(dist.sum()),source='Current joint Relate focal subtree; callable distances recomputed, not physical unmasked gaps'))

def coalescence(i):
 t=target(i);out=ROOT/'coalescence'/t
 if (out/'completion.json').exists():return
 attempt=out/f'attempt_{os.environ.get("SLURM_JOB_ID",time.time_ns())}';attempt.mkdir(exist_ok=True)
 for ci in range(1,15):
  raw=read(ROOT/'raw'/t/f'chr{ci}/completion.json')['prefix']
  for suffix in ['.anc','.mut']:dest=attempt/f'input_chr{ci}{suffix}';dest.symlink_to(textfile(Path(raw+suffix))) if not dest.exists() else None
 pop=Path(read(ROOT/'raw'/t/'chr1/completion.json')['prefix']+'.poplabels')
 c=config();run(['bash',RELATE/'scripts/EstimatePopulationSize/EstimatePopulationSize.sh','-i',attempt/'input','-o','focal','-m',str(c['mu']),'--poplabels',pop,'--first_chr','1','--last_chr','14','--num_iter',str(c['coalescence_iterations']),'--threads',os.environ.get('SLURM_CPUS_PER_TASK','32'),'--years_per_gen','1','--bins',c['coalescence_bins'],'--seed',str(c['seed']+i),'--noplot'],attempt,attempt/'estimate.log')
 coal=attempt/'focal.coal';lines=coal.read_text().splitlines();rates=np.array(list(map(float,lines[2].split()[2:])));assert np.isfinite(rates).all() and (rates>0).all()
 for ci in range(1,15):assert textfile(attempt/f'focal_chr{ci}.anc').exists() and textfile(attempt/f'focal_chr{ci}.mut').exists()
 write(out/'completion.json',dict(state='complete',target=t,prefix=str(attempt/'focal'),coal=str(coal),coal_sha256=digest(coal),method='Author focal-only genomewide coalescence/branch reestimation',iterations=c['coalescence_iterations'],explicit_migration_model=False))

def fit(i):
 q=case(i);out=ROOT/'runs'/f'fit_{i:04d}';out.mkdir(exist_ok=True)
 if (out/'completion.json').exists():return
 cfg=config();background=read(ROOT/'coalescence'/q['target']/'completion.json');start=time.monotonic()
 def status(state,**extra):write(out/'status.json',dict(state=state,fit_id=i,case=q,seconds=time.monotonic()-start,**extra))
 if not (out/'preparation.json').exists():
  status('sampling_focal_branch_lengths');ci=int(q['chrom'].split('_')[-1]);attempt=out/f'preparation_{os.environ.get("SLURM_JOB_ID",time.time_ns())}';attempt.mkdir(exist_ok=True);prefix=attempt/'sampled';position=int(q['position1'])
  run(['bash',RELATE/'scripts/SampleBranchLengths/SampleBranchLengths.sh','-i',background['prefix']+f'_chr{ci}','-o',prefix,'--mu',str(cfg['mu']),'--coal',background['coal'],'--num_samples',str(cfg['sampled_trees']),'--format','n','--first_bp',str(position),'--last_bp',str(position),'--seed',str(q['seed'])],attempt,attempt/'sampling.log')
  with np.load(AGE/'inputs'/q['chrom']/f'block_{(position-1)//1000000:03d}.npz') as z:
   j=int(np.searchsorted(z['positions'],position-1));assert z['positions'][j]==position-1;full=z['haplotypes'][j];h=full[:36] if q['target']=='anc' else full[36:]
  expected=[q['dated_derived_base'] if v else q['ancestral_proxy'] for v in h]
  with Path(str(prefix)+'.sites').open() as f:
   names=next(f).split()[1:];site=[line.split()[1] for line in f if line.strip() and line.split()[0]==str(position)]
  if names!=list(map(str,range(len(h)))) or len(site)!=1 or list(site[0])!=expected:
   write(out/'completion.json',dict(state='ineligible_mapping',case=q,reason='Focal branch sampler changed or omitted original phased allele carriers; no allele replacement',not_biological_failure=True));return
  lines=Path(str(prefix)+'.newick').read_text().splitlines();header=[x for x in lines if x.startswith('#')];trees=[x for x in lines if x and not x.startswith('#')];retained=trees[cfg['burnin']::cfg['thin']];assert len(retained)==cfg['retained_trees']
  (attempt/'retained.newick').write_text('\n'.join(header[:1]+retained)+'\n');(attempt/'derived.txt').write_text(''.join(f'{int(v)}\n' for v in h))
  run([PY,ROOT/'software/relate_to_clues_compat.py','--RelateSamples','retained.newick','--DerivedFile','derived.txt','--out','converted'],attempt,attempt/'conversion.log')
  edits=attempt/'converted_derived.txt'
  if edits.exists() and not np.array_equal(np.loadtxt(edits,dtype=int),h):
   write(out/'completion.json',dict(state='ineligible_mapping',case=q,reason='Converter requires allele edits; original phased states retained',not_biological_failure=True));return
  times=attempt/'converted_times.txt';contents=times.read_text();assert len(contents.splitlines())==2*cfg['retained_trees']
  # Explicit empty ancient-sample headers disambiguate modern singleton input.
  times.write_text('\n\n'+contents)
  write(out/'preparation.json',dict(times=str(times),phase_frequency=float(h.mean()),n_derived=int(h.sum()),n_ancestral=int(len(h)-h.sum()),coal=background['coal'],coal_sha256=background['coal_sha256'],converter_allele_edits=0,retained_trees=len(retained)))
 prep=read(out/'preparation.json');assert digest(prep['coal'])==prep['coal_sha256'];status('CLUES2_recent_trajectory',preparation=prep)
 prefix=out/f'inference_{os.environ.get("SLURM_JOB_ID",time.time_ns())}'
 run([PY,SELF,'infer',str(q['seed']),'--times',prep['times'],'--coal',prep['coal'],'--popFreq',str(prep['phase_frequency']),'--out',prefix,'--tCutoff',str(cfg['horizon_generations']),'--df',str(cfg['frequency_grid']),'--CI',str(cfg['selection_CI']),'--integration_points',str(cfg['selection_integration_points']),'--h',str(cfg['dominance']),'--sMax',str(cfg['s_max'])],out,out/'inference.log')
 f=np.loadtxt(str(prefix)+'_freqs.txt',delimiter=',');post=np.loadtxt(str(prefix)+'_post.txt',delimiter=',');assert post.shape[0]==len(f) and post.shape[1] in [cfg['horizon_generations'],cfg['horizon_generations']-1] and np.isfinite(post).all() and (post>=0).all()
 sums=post.sum(0);assert np.allclose(sums,1,rtol=1e-5,atol=1e-8)
 ix=np.unique(np.linspace(0,post.shape[1]-1,min(1001,post.shape[1])).astype(int));p=post[:,ix]/sums[ix];cdf=p.cumsum(0);means=f@p;quant=lambda v:f[(cdf>=v).argmax(0)]
 traj=[dict(generations_before_present=int(t),mean=float(m),median=float(md),q025=float(lo),q975=float(hi)) for t,m,md,lo,hi in zip(ix,means,quant(.5),quant(.025),quant(.975))]
 table(out/'trajectory.tsv',traj)
 for suffix in ['_post.txt','_freqs.txt']:
  p=Path(str(prefix)+suffix)
  with p.open('rb') as src,gzip.open(str(p)+'.gz','wb') as dst:shutil.copyfileobj(src,dst)
  p.unlink()
 write(out/'completion.json',dict(state='complete',case=q,seconds=time.monotonic()-start,preparation=prep,prefix=str(prefix),trajectory=str(out/'trajectory.tsv'),posterior_columns=post.shape[1],inference=tsv(Path(str(prefix)+'_inference.txt')),conditional_single_population=True,full_mutation_lifetime=False))

def infer():
 np.random.seed(int(sys.argv[2]));sys.argv=[str(ROOT/'software/inference_io_compat.py')]+sys.argv[3:];sys.path.insert(0,str(CLUES));runpy.run_path(str(ROOT/'software/inference_io_compat.py'),run_name='__main__')

def report():
 cases=read(ROOT/'design/fit_cases.json');rr=[];curves=[]
 for q in cases:
  d=read(ROOT/'runs'/f'fit_{q["fit_id"]:04d}'/'completion.json');row=dict(q,state=d['state'],CLUES_seconds=d.get('seconds'),missing_reason=d.get('reason',''))
  if d['state']=='complete':
   row.update(d['inference'][0]);row['trajectory']=d['trajectory']
   for t in tsv(d['trajectory']):curves.append(dict(fit_id=q['fit_id'],target=q['target'],window_class=q['diploshic_class'],chrom=q['chrom'],position1=q['position1'],focal_enriched_state=q['focal_enriched_state'],**t))
  rr.append(row)
 table(ROOT/'results/fit_summary.tsv',rr)
 assert curves,'No CLUES trajectory finished; do not draw fabricated results'
 table(ROOT/'results/all_trajectories.tsv',curves)
 write(ROOT/'results/data_completion.json',dict(state='complete',planned=len(cases),successful=sum(q['state']=='complete' for q in rr),mapping_ineligible=sum(q['state']=='ineligible_mapping' for q in rr),original_window_manifest=1213,lookback=10000))
 update_md('All eligible fits reached a terminal audited state; trajectory figure rendering follows.')

def plot():
 run(['bash','-c',f'source {ROOT}/software/R_environment.sh\nRscript {ROOT}/software/plot_trajectories.R {ROOT}'],ROOT,ROOT/'logs/plot.log')
 # Geometry/text auditors inspect the R exports without drawing new content.
 run([B/'tools/discoal_report_env/bin/python',ROOT/'software/figure_qa.py'],ROOT,ROOT/'logs/plot.log')
 update_md('Trajectory figure exported and automatically audited; final visual review remains explicit.')

def update_md(status):
 marker='<!-- NORTH_FST_CLUES2_20261107 -->'
 data=read(ROOT/'results/data_completion.json') if (ROOT/'results/data_completion.json').exists() else {}
 text=marker+'\n## Current northern FST-marker CLUES2 trajectories — 7 November 2026\n\n'
 text+='User requested derived-allele trajectories at the same FST markers, comparing hard/soft windows in ancestral/derived groups on one figure. New independent root `selection_scans/clues2_north_fst_trajectories_20261107/`; controller `scripts/20261107_north_fst_clues.py`. Current status: '+status+'\n\n'
 text+='The candidate set has no extra diPloSHIC score cutoff. Of 625 dated FST markers, 347 are observed-segregating and initially eligible: ancestral hard 106/164, ancestral soft 66/107, derived hard 10/19, derived soft 165/335. The 158 absent and 120 fixed markers remain in the manifest without epsilon frequencies or allele reversal. All 1,213 window observations retain their missingness and eligibility reasons. No SNP is replaced because its trajectory is uninteresting.\n\n'
 text+='The published route extracts focal-group subtrees from the current genomewide 92-haplotype Relate genealogies, recomputes callable distances, and estimates focal coalescence histories and branch lengths with the author workflow (10 iterations, 32 CPUs). We then sample 200 branch-length trees, discard the first 100, retain every fifth tree (20 total), convert them to CLUES2 input and reconstruct trajectories. Settings: mutation rate 1.5e-8 per base per generation; generation time 1 year; h=0.5; sMax=0.1; frequency grid df=450; 10 selection-integration points; constant s; 95% s interval. Times remain physical generations, with no Q100 scaling. The initial lookback is 10,000 generations, supported by completed pilot runtime evidence. This describes recent frequency history, not the full allele lifetime or a test across the approximately 207,000-generation split. Ordinary CLUES2 does not jointly infer migration, selfing or population structure. Existing Relate ages and classifiers are unchanged.\n\n'
 text+='Minimal I/O compatibility fixes retain singleton-derived and singleton-ancestral cases: singleton MRCA handling in the converter, empty coalescence-event rows in the parser, and explicit empty ancient-sample headers. Analytical fixtures and exact author-example input-parsing parity passed before fitting; the likelihood and HMM are unchanged. The original allele carriers and Porch-polarized derived nucleotide must match sampler/converter states. Unsupported mappings retain reasons rather than chromosome edits. Native posterior matrices are compressed after checked pointwise summaries. Optional empty annotations in focal-subtree mutation files are removed for compatibility with the author downstream parser; all 11 canonical mutation fields and recalculated callable distances are retained.\n\n'
 text+='The planned R figure overlays every successful posterior-mean trajectory by hard/soft window class, with separate ancestral/derived panels and a separately labelled focal-enriched subset. Across-marker median and IQR are descriptive, distinct from each SNP posterior 95% interval retained in the source tables. Conditioning on modern frequency and FST ascertainment limits class comparisons. Resource-only recovery, preservation of completed work, automatic collection and export are enabled, without an artificial concurrency cap.\n\n'
 if data:text+=f'Current collected counts: {data}.\n\n'
 text+='Sources: [Relate modules](https://myersgroup.github.io/relate/modules.html), [CLUES2 author implementation](https://github.com/avaughn271/CLUES2), [Vaughn & Nielsen 2024](https://doi.org/10.1093/molbev/msae156). Previously checked empirical Relate/CLUES examples are retained below. The Mimulus FST ascertainment and partial-selfing interpretation are project-specific adaptations.\n<!-- /NORTH_FST_CLUES2_20261107 -->\n\n'
 for name in ['36_CLUES2_allele_trajectory_analysis_plan.md','23_relate_tmrca_sweep_windows.md','20_current_chapter_results_summary.md']:
  p=B/name;old=p.read_text();pat=re.escape(marker)+'.*?'+re.escape('<!-- /NORTH_FST_CLUES2_20261107 -->')+r'\n*';p.write_text(text+re.sub(pat,'',old,flags=re.S))

def done(stage,i):
 if stage=='subtree':return (ROOT/'raw'/('anc' if i<=14 else 'der')/f'chr{(i-1)%14+1}/completion.json').exists()
 if stage=='coalescence':return (ROOT/'coalescence'/target(i)/'completion.json').exists()
 if stage=='fit':return (ROOT/'runs'/f'fit_{i:04d}/completion.json').exists()
 return (ROOT/'results'/('data_completion.json' if stage=='report' else 'figure_completion.json')).exists()
def specs(stage):return {'subtree':(8,1,4),'coalescence':(64,32,23),'fit':(8,1,2),'report':(8,1,2),'plot':(8,1,2)}[stage]
def submit(stage,ids,mem=None,hours=None,source_job=None):
 mem=mem or specs(stage)[0];cpus=specs(stage)[1];hours=hours or specs(stage)[2];resource=module('resources',B/'scripts/20261106_resource_autorecovery.py');part=resource.partition(mem,hours)
 expression=','.join(map(str,ids));path=ROOT/'jobs'/f'{stage}_{time.time_ns()}.sbatch'
 path.write_text(f'#!/bin/bash\n#SBATCH --job-name=nfstclues_{stage}\n#SBATCH --partition={part}\n#SBATCH --cpus-per-task={cpus}\n#SBATCH --mem={mem}G\n#SBATCH --time={hours}:00:00\n#SBATCH --requeue\n#SBATCH --open-mode=append\nset -euo pipefail\ncd {B}\nexport OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1\nexport NUMBA_CACHE_DIR="${{SLURM_TMPDIR:-/tmp}}/nfstclues_${{SLURM_JOB_ID}}"\n{PY} -I -B {SELF} {stage} "$SLURM_ARRAY_TASK_ID"\n')
 job=subprocess.check_output(['sbatch','--parsable','--array='+expression,'--output='+str(ROOT/'logs/%x_%A_%a.out'),'--error='+str(ROOT/'logs/%x_%A_%a.err'),str(path)],text=True).strip().split(';')[0]
 append(ROOT/'design/jobs.jsonl',dict(job=job,stage=stage,ids=list(ids),mem=mem,hours=hours,cpus=cpus,source_job=source_job,time=time.time()));return job
def ensure(stage,ids):
 ledger=[json.loads(x) for x in (ROOT/'design/jobs.jsonl').read_text().splitlines()] if (ROOT/'design/jobs.jsonl').exists() else []
 latest={i:j for j in ledger if j['stage']==stage for i in j['ids']};fresh=[i for i in ids if i not in latest and not done(stage,i)]
 if fresh:submit(stage,fresh)
 attention=[];retry=[];jobs=sorted({j['job'] for j in latest.values()})
 if jobs:
  states={x.split('|')[0]:x.split('|')[1].split()[0].rstrip('+') for x in subprocess.check_output(['sacct','-j',','.join(jobs),'-X','-n','-P','--format=JobID,State'],text=True).splitlines() if '|' in x}
  live=set(subprocess.check_output(['squeue','-u','ps2327','-h','-r','-o','%i'],text=True).splitlines());resource=module('recovery',B/'scripts/20261106_resource_autorecovery.py')
  for i,j in latest.items():
   if i not in ids or done(stage,i):continue
   key=f'{j["job"]}_{i}';state=states.get(key,'UNKNOWN')
   if key in live or state in ACTIVE or state=='UNKNOWN':continue
   err=ROOT/'logs'/f'nfstclues_{stage}_{j["job"]}_{i}.err';msg=err.read_text()[-8000:] if err.exists() else ''
   reason=resource.classify(state,msg,0,0)
   if reason:
    mem=j['mem']*2 if reason=='memory' else j['mem'];hours=j['hours']*2 if reason=='time' else j['hours'];new=submit(stage,[i],mem,hours,key);retry.append(dict(old=key,new=new,reason=reason))
   else:attention.append(dict(job=key,state=state,reason='User cancellation or code/numerical failure; no automatic parameter change',stderr=msg[-1500:]))
 append(ROOT/'results/monitor_checks.jsonl',dict(stage=stage,planned=len(ids),completed=sum(done(stage,i) for i in ids),attention=attention,retry=retry,time=time.time()))
 return all(done(stage,i) for i in ids)
def launch_monitor(after=None):
 p=ROOT/'jobs'/f'monitor_{time.time_ns()}.sbatch';p.write_text(f'#!/bin/bash\n#SBATCH --job-name=nfstclues_monitor\n#SBATCH --partition=day,ycga\n#SBATCH --cpus-per-task=1\n#SBATCH --mem=2G\n#SBATCH --time=24:00:00\n#SBATCH --requeue\nset -euo pipefail\ncd {B}\nexport OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1\n{PY} -I -B {SELF} monitor\n')
 args=['sbatch','--parsable','--output='+str(ROOT/'logs/monitor_%j.out'),'--error='+str(ROOT/'logs/monitor_%j.err')]
 if after:args+=['--dependency=afterany:'+after]
 job=subprocess.check_output(args+[str(p)],text=True).strip().split(';')[0];append(ROOT/'design/monitors.jsonl',dict(job=job,after=after,time=time.time()));return job
def monitor():
 with (ROOT/'design/monitor.lock').open('a') as lock:
  try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  except BlockingIOError:return
  started=time.monotonic();cases=read(ROOT/'design/fit_cases.json')
  while not (ROOT/'design/USER_STOPPED.json').exists():
   try:
    # First real extraction is retained; then release all chromosomes at once.
    if ensure('subtree',[1]):
     ensure('subtree',list(range(1,29)))
     for ti,t in enumerate(['anc','der'],1):
      subids=list(range(1,15)) if t=='anc' else list(range(15,29))
      if all(done('subtree',i) for i in subids) and ensure('coalescence',[ti]):
       ids=[q['fit_id'] for q in cases if q['target']==t]
       first=[next(q['fit_id'] for q in cases if q['target']==t and q['diploshic_class']==cl) for cl in ['hard','soft']]
       if ensure('fit',first):ensure('fit',ids)
     if all(done('fit',q['fit_id']) for q in cases):
      if ensure('report',[1]) and ensure('plot',[1]):
       write(ROOT/'results/completion.json',dict(state='data_and_automatic_figure_complete',visual_review_pending=True,time=time.time()));return
    write(ROOT/'results/status.json',dict(heartbeat=time.time(),monitor_job=os.environ.get('SLURM_JOB_ID'),focal_chromosomes=sum(done('subtree',i) for i in range(1,29)),focal_backgrounds=sum(done('coalescence',i) for i in [1,2]),completed_fits=sum(done('fit',q['fit_id']) for q in cases),planned_fits=len(cases)))
   except Exception as e:append(ROOT/'results/monitor_errors.jsonl',dict(error=repr(e),traceback=traceback.format_exc(),time=time.time()))
   if time.monotonic()-started>22*3600:launch_monitor(os.environ.get('SLURM_JOB_ID'));return
   time.sleep(45)

if __name__=='__main__':
 mode=sys.argv[1]
 if mode=='prepare':prepare()
 elif mode=='infer':infer()
 elif mode=='monitor':verify();monitor()
 elif mode=='launch':
  prepare();verify();assert read(ROOT/'design/compatibility_checks.json')['state']=='pass';print(launch_monitor())
 elif mode in ['report','plot']:verify();globals()[mode]()
 else:verify();{'subtree':subtree,'coalescence':coalescence,'fit':fit}[mode](int(sys.argv[2]))
