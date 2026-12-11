from pathlib import Path
import collections,csv,fcntl,gzip,json,math,os,shutil,subprocess,sys,time
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import helpers as H
EXT=H.EXT;B=H.B;R=None;PAIR=None
RELATE=B/'tools/relate/relate_v1.2.4_x86_64_static'
ROOTS={'coast':(B/'fsc_coast_fourfold_N3_20261110',B/'selection_scans/coast_moments_fsc_matched_3epoch_20261110'),'south':(B/'fsc_south_reoptimization_20261110',B/'selection_scans/south_moments_SC_support_20261116')}
RECIPES=['maximum_Hudson_FST_sensitivity','native_default_top1_iSAFE']
def configuration():
 c=H.read(R/'design/contract.json')
 if (R/'inputs/fsc_choice.json').exists():c['initial_haploid_N']=H.read(R/'inputs/fsc_choice.json')['initial_haploid_N']
 return c
def native():
 m=H.module('native_relate_pair_'+PAIR,EXT/'software/native_workflow.py');m.B=B;m.ROOT=R;m.PY=H.PY;m.RELATE=RELATE;m.cfg=configuration;return m
def bind_fsc():
 p=R/'inputs/fsc_choice.json'
 if p.exists():assert H.digest(p)==H.read(R/'design/fsc_choice_binding.json')['sha256'];return True
 fsc,_=ROOTS[PAIR];ready=fsc/'results/original_fit_completion.json'
 if not ready.exists() or (PAIR=='south' and not (fsc/'results/point_sensitivity_comparison.json').exists()):return False
 f=H.read(ready);model=f['working_AIC_winner'];source=fsc/'results/models'/model/'best_joint_MLE.json';point=H.read(source);n=float(point['NROOT']);assert n>0 and np.isfinite(n)
 q=dict(model=model,initial_haploid_N=n,root_diploid_Ne=n/2,split_generations=float(point['TSPLIT']),source=str(source),source_SHA256=H.digest(source),selection_source=str(ready),selection_SHA256=H.digest(ready),all_FSC_parameters_archived=point,parameters_actually_passed_to_Relate=['NROOT_as_scalar_initial_N'],FSC_epochs_migration_split_not_imposed=True,time=time.time())
 H.write(p,q);H.write(R/'design/fsc_choice_binding.json',dict(sha256=H.digest(p)));return True
def stage_native(stage,i):
 m=native();fn={'input':m.input_chrom,'mask':m.ancestral_mask,'initial':m.initial,'coalescence':lambda _:m.coalescence(),'markers':m.markers}[stage];fn(i)
 if stage=='input':p=R/'inputs'/f'Chr_{i:02d}'/'completion.json'
 elif stage=='mask':p=R/'inputs'/f'Chr_{i:02d}'/'ancestral_mask_completion.json'
 elif stage=='initial':p=R/'initial'/f'complete_{i}.json'
 elif stage=='coalescence':p=R/'coalescence/completion.json'
 else:p=R/'markers'/f'window_{i:05d}'/'completion.json'
 H.write(H.directory(stage,i)/'completion.json',dict(state='complete',native_completion=str(p),sha256=H.digest(p)))
def construct_cases():
 if (R/'design/cases.json').exists():return
 observations=[];grouped=collections.defaultdict(list)
 for w in H.read(R/'design/windows.json'):
  q=H.read(R/'markers'/f'window_{w["task_id"]:05d}'/'completion.json')
  for recipe in RECIPES:
   m=q['markers'].get(recipe);x=dict(w,marker_kind=recipe,marker_present=m is not None)
   if m:
    x.update(m);x['focal_enriched_derived']=x['target_derived_frequency']>x['observed_derived_frequency_der' if w['target']=='anc' else 'observed_derived_frequency_anc'];key=(w['chrom'],m['position1'],m['ancestral_proxy'],m['dated_derived_base']);grouped[key].append(len(observations))
   else:x['missing_reason']=q['missing_reason'] or 'No eligible central FST marker'
   observations.append(x)
 cases=[];cache={};nh=2*sum(map(len,configuration()['groups'].values()))
 for (chrom,pos,a,d),obs in sorted(grouped.items()):
  key=(chrom,(pos-1)//1000000)
  if cache.get('key')!=key:
   with np.load(R/'inputs'/chrom/f'block_{key[1]:03d}.npz') as z:cache=dict(key=key,positions=z['positions'],haplotypes=z['haplotypes'])
  j=int(np.searchsorted(cache['positions'],pos-1));assert cache['positions'][j]==pos-1;h=cache['haplotypes'][j];assert len(h)==nh and set(h.tolist())=={0,1}
  c=dict(id=len(cases)+1,chrom=chrom,position1=pos,ancestral_base=a,derived_base=d,carriers=np.flatnonzero(h==1).tolist(),expected_sites=''.join(d if v else a for v in h),observation_indices=obs)
  for k in obs:observations[k]['unique_mutation_id']=c['id']
  cases.append(c)
 H.write(R/'design/marker_observations.json',observations);H.table(R/'results/marker_observations.tsv',observations);H.write(R/'design/cases.json',cases)
 H.write(R/'results/marker_fixture.json',dict(windows=len(observations)//2,slots=len(observations),present=sum(x['marker_present'] for x in observations),unique_mutations=len(cases),haplotypes=nh,carriers_verified=True,source_missing_slots_retained=True,one_case_per_unique_polarized_mutation=True))
def mapping(i):
 wanted={c['position1'] for c in H.cases() if c['chrom']==f'Chr_{i:02d}'};found={};m=native()
 with m.open_text(R/'coalescence'/f'pool_chr{i}.mut') as f:
  for q in csv.DictReader(f,delimiter=';'):
   p=int(q['pos_of_snp'])
   if p in wanted:found[str(p)]=q
 H.write(R/'mappings'/f'Chr_{i:02d}.json',found);H.write(H.directory('mapping',i)/'completion.json',dict(state='complete',requested=len(wanted),found=len(found)))
def age(i):
 c=H.case(i);cfg=configuration();m=native();d=H.directory('age',i);pos=c['position1'];ci=int(c['chrom'].split('_')[-1]);mapping=H.read(R/'mappings'/f'{c["chrom"]}.json').get(str(pos));rec=dict(case=c,mapping_usable=m.mapping_ok(mapping),age_reason='usable' if m.mapping_ok(mapping) else 'Missing/flipped/unmapped/multibranch; frozen marker not replaced')
 if not m.mapping_ok(mapping):H.write(d/'completion.json',rec);return
 assert mapping['ancestral_allele/alternative_allele'].strip().split('/')==[c['ancestral_base'],c['derived_base']]
 seed=(cfg['seed']+ci*1000003+pos)%2147483646+1;prefix=d/f'sampled_{pos}'
 m.run(['bash',RELATE/'scripts/SampleBranchLengths/SampleBranchLengths.sh','-i',R/'coalescence'/f'pool_chr{ci}','-o',prefix,'-m',str(cfg['mu']),'--coal',R/'coalescence/pool.coal','--format','n','--num_samples',str(cfg['branch_samples']),'--first_bp',str(pos),'--last_bp',str(pos),'--seed',str(seed)],d,d/'sampling.log')
 site=[]
 with Path(str(prefix)+'.sites').open() as f:
  names=next(f).split()[1:];next(f)
  for line in f:
   a=line.split()
   if int(a[0])==pos:site=list(a[1])
 nh=2*sum(map(len,cfg['groups'].values()));edited=names!=list(map(str,range(nh))) or ''.join(site)!=c['expected_sites'];bounds=[]
 if not edited:
  with Path(str(prefix)+'.newick').open() as f:
   for j,line in enumerate(line for line in f if not line.startswith('#')):
    if j<cfg['burnin'] or (j-cfg['burnin'])%cfg['thin']:continue
    b=m.newick_branch(line.rstrip().split('\t')[-1],np.array(c['carriers']))
    if b is None:edited=True;break
    bounds.append(b)
 if not edited and len(bounds)==cfg['retained_draws']:
  bounds=np.array(bounds);assert np.isfinite(bounds).all() and (bounds[:,1]>=bounds[:,0]).all() and (bounds>=0).all();rng=np.random.default_rng(seed+1);draw=(bounds[:,0,None]+np.diff(bounds,axis=1)*rng.random((len(bounds),100))).ravel();np.savez_compressed(d/'branch_draws.npz',branch_bounds=bounds,mutation_age_draws=draw)
  rec.update(carrier_state_edits=False,retained_branch_draws=len(bounds),allele_age_median=float(np.median(draw)),allele_age_lower95=float(np.quantile(draw,.025)),allele_age_upper95=float(np.quantile(draw,.975)),branch_lower_median=float(np.median(bounds[:,0])),branch_upper_median=float(np.median(bounds[:,1])),sampling_convergence_not_established=True)
 else:rec.update(mapping_usable=False,carrier_state_edits=edited,age_reason='Sampler carrier mismatch or nonsingle branch; retained as missing')
 for suffix in ['.newick','.sites']:
  p=Path(str(prefix)+suffix)
  if p.exists():
   with p.open('rb') as a,gzip.open(str(p)+'.gz','wb') as b:shutil.copyfileobj(a,b)
   p.unlink()
 p=Path(str(prefix)+'.dist')
 if p.exists():rec['copied_dist_sha256']=H.digest(p);p.unlink()
 H.write(d/'completion.json',rec)
def dating_report(i):
 observations=H.read(R/'design/marker_observations.json');ages={c['id']:H.read(H.directory('age',c['id'])/'completion.json') for c in H.cases()};out=[]
 for x in observations:
  q=dict(x);a=ages.get(q.get('unique_mutation_id'));q.update(date_available=bool(a and 'allele_age_median' in a))
  if a:q.update({k:v for k,v in a.items() if k!='case'})
  out.append(q)
 H.table(R/'results/candidate_mutation_ages.tsv',out);H.write(R/'results/dating_completion.json',dict(state='complete',marker_slots=len(out),dated_observations=sum(x['date_available'] for x in out),unique_mutations=len(ages),unique_dated=sum('allele_age_median' in a for a in ages.values()),conditional_age_intervals=True,sampler_convergence_established=False,time=time.time()));H.write(H.directory('dating_report',i)/'completion.json',H.read(R/'results/dating_completion.json'))
def read_splits():
 fsc,mom=ROOTS[PAIR]
 parents={label:(p/'results/completion.json').exists() for label,p in [('FSC',fsc),('moments',mom)]}
 if not all(parents.values()):
  H.write(R/'results/split_CI_gate.json',dict(state='waiting_for_parent_split_CIs',parents_complete=parents,no_placeholder_CI=True,time=time.time()));return None
 fc=H.read(fsc/'results/completion.json');mc=H.read(mom/'results/completion.json')
 files=[fsc/'results/bootstrap_conditional_intervals.tsv',fsc/'results/bootstrap_joint_estimates.tsv',mom/'results/conditional_bootstrap_intervals.tsv',mom/'results/block_bootstrap_parameters.tsv']
 if fc.get('bootstrap_replicates')!=100 or mc.get('bootstrap_replicates')!=100 or not all(p.exists() for p in files):
  H.write(R/'results/split_CI_gate.json',dict(state='waiting_missing_validated_split_CIs',parents_complete=parents,
   FSC_bootstrap_replicates=fc.get('bootstrap_replicates'),moments_bootstrap_replicates=mc.get('bootstrap_replicates'),
   missing_files=[str(p) for p in files if not p.exists()],attention='Completed parent does not supply the required100validated split bootstrap draws;dating tables continue without final pre/post classification',no_placeholder_CI=True,time=time.time()));return None
 mom_model=mc.get('conditional_model') or mc['winner']
 fr=next(x for x in H.rows(fsc/'results/bootstrap_conditional_intervals.tsv') if x['parameter']=='TSPLIT');mr=next(x for x in H.rows(mom/'results/conditional_bootstrap_intervals.tsv') if x['parameter']=='split_generations');mp=next(x for x in H.rows(mom/'results/model_comparison.tsv') if x['model']==mom_model);out=[]
 for engine,root,rec,key,lo,hi,point,model,table in [('FSC',fsc,fr,'TSPLIT','lower','upper',fc['point_split_generations'],fc['working_AIC_winner'],'bootstrap_joint_estimates.tsv'),('moments',mom,mr,'split_generations','lower95','upper95',mp['split_generations'],mom_model,'block_bootstrap_parameters.tsv')]:
  rows=H.rows(root/'results'/table);vals=np.array([float(x[key]) for x in rows]);assert len(vals)==100 and np.isfinite(vals).all() and (vals>0).all();low,high=float(rec[lo]),float(rec[hi]);assert np.allclose(np.quantile(vals,[.025,.975]),[low,high],rtol=1e-9,atol=1e-6)
  out.append(dict(engine=engine,model=model,point=float(point),lower95=low,upper95=high,bootstrap_replicates=100,point_outside_bootstrap_interval=not low<=float(point)<=high))
 H.write(R/'results/split_CI_gate.json',dict(state='passed',parents_complete=parents,split_intervals=out,no_placeholder_CI=True,time=time.time()));return out
def category(lo,hi,slo,shi):return 'pre' if lo>shi else 'post' if hi<slo else 'ambiguous'
def final_report(i):
 splits=read_splits();assert splits;H.table(R/'results/split_reference_intervals.tsv',splits);rows=H.rows(R/'results/candidate_mutation_ages.tsv');summaries=[];ranked=[]
 for recipe in RECIPES:
  for target in ['anc','der']:
   rr=[x for x in rows if x['marker_kind']==recipe and x['target']==target and x['date_available']=='True'];rr.sort(key=lambda x:(float(x['allele_age_median']),x['chrom'],int(x['position1'])))
   for rank,q in enumerate(rr,1):ranked.append(dict(marker_recipe=recipe,target=target,window_class=q['diploshic_class'],task_id=q['task_id'],unique_mutation_id=q['unique_mutation_id'],chrom=q['chrom'],position1=q['position1'],ancestral=q['ancestral_proxy'],derived=q['dated_derived_base'],age_median=q['allele_age_median'],age_lower95=q['allele_age_lower95'],age_upper95=q['allele_age_upper95'],diploshic_score=q['diploshic_winning_score'],age_rank=rank))
   for sweep in ['hard','soft']:
    for cutoff in [0,.5,.6,.7,.8,.9,.95,.99]:
     for subset in ['all_markers','focal_enriched_derived']:
      base=[x for x in rows if x['marker_kind']==recipe and x['target']==target and x['diploshic_class']==sweep and float(x['diploshic_winning_score'])>=cutoff and (subset=='all_markers' or x.get('focal_enriched_derived')=='True')];good=[x for x in base if x['date_available']=='True']
      for s in splits:
       ci=collections.Counter(category(float(x['allele_age_lower95']),float(x['allele_age_upper95']),s['lower95'],s['upper95']) for x in good)
       point_interval=collections.Counter(category(float(x['allele_age_lower95']),float(x['allele_age_upper95']),s['point'],s['point']) for x in good)
       median_point=collections.Counter('pre' if float(x['allele_age_median'])>s['point'] else 'post' if float(x['allele_age_median'])<s['point'] else 'equal' for x in good)
       summaries.append(dict(marker_recipe=recipe,target=target,window_class=sweep,winning_score_cutoff=cutoff,subset=subset,split_engine=s['engine'],split_model=s['model'],window_denominator=len(base),dated=len(good),missing=len(base)-len(good),**{k:ci[k] for k in ['pre','post','ambiguous']},**{k+'_fraction':ci[k]/len(good) if good else '' for k in ['pre','post','ambiguous']},
        **{'point_'+k:point_interval[k] for k in ['pre','post','ambiguous']},
        **{'median_point_'+k:median_point[k] for k in ['pre','post','equal']},median_age=float(np.median([float(x['allele_age_median']) for x in good])) if good else ''))
 H.table(R/'results/ranked_marker_ages.tsv',ranked);H.table(R/'results/prepost_support_summary.tsv',summaries);H.write(R/'results/plot_metadata.json',dict(full_windows_by_target=dict(collections.Counter(w['target'] for w in H.read(R/'design/windows.json'))),dated_observations=len(ranked)));H.run(['bash',str(EXT/'software/render.sh'),str(R),PAIR],B,R/'logs/render.log')
 result=dict(state='analysis_and_figures_complete_visual_QA_pending',dated_observations=len(ranked),split_intervals=splits,conditional_age_intervals=True,sampler_convergence_established=False,time=time.time());H.write(R/'results/completion.json',result);H.write(H.directory('final_report',i)/'completion.json',result);H.write(R/'results/status.json',result);docs()
def docs():
 lines=['## Coast/South Relate extension, 10 November 2026','', 'The current six-group diPloSHIC registry supplies 50-kb hard/soft targets (550-kb contexts). Each pair is pooled for whole-chromosome Relate: Coast 23+17 diploids/80 haplotypes; South 23+22/90. Inputs follow North exactly: matched pair-only Beagle5.4 phase/imputation with original called-genotype parity, constant4cM/Mb map, mu1.5e-8 and one-year generations. Existing all131-sample phases used default1cM/Mb and are preserved; they are not substituted. Porch homozygous calls polarize SNPs and restrict callable exposure at all bases.','', 'Each pair uses its own selected paired FSC joint NROOT directly as the initial haploid-copy scalar; native Relate then estimates a pooled coalescence history for10iterations. FSC migration, splits and size epochs are not imposed. South waits for the new reoptimization point comparison, not the stopped1.44m branch. Marker recipes reproduce North: native default top1 group iSAFE (adaptive donors; central-frequency<.95) and maximum Hudson FST sensitivity. Polarized derived mutations are dated irrespective of which allele is enriched in the focal group; flags preserve this distinction. Candidate markers are not confirmed causal alleles. Missing markers/mapping/carrier failures are retained. Unique mutations are sampled once per pair and shared across observations.','', 'Author branch sampling uses200draws, burn100/thin2 (50retained), then100uniform within-branch draws per retained interval. These are conditional intervals; sampler convergence and full genealogy uncertainty have not been established. Final pre/post/ambiguous classifications and ranked four-panel FST/iSAFE plots wait for actual100-bootstrap FSC and moments split intervals from each pair. Rules: age lower>split upper→pre; age upper<split lower→post; otherwise ambiguous. Point/interval and support-cutoff summaries are separate; no joint origin posterior is claimed.','', 'Automatic main stages: matched phase/input→all-base ancestry mask→whole-chromosome genealogies→pooled coalescence→marker mapping→unique mutation ages→all-source dating tables→actual-CI comparison/plots. Resource-only recovery preserves cases/seeds and completed work; no array concurrency cap. North and all explicit stops remain unchanged.','']
 for pair in ['coast','south']:
  root=EXT/pair;p=root/'results/status.json';s=H.read(p) if p.exists() else {'state':'prepared'};lines.append(f'- **{pair}**: `{s["state"]}`; completed stages `{s.get("completed",{})}`. Root `{root.relative_to(B)}/`.')
  counts=collections.Counter((w['target'],w['diploshic_class']) for w in H.read(root/'design/windows.json'));lines.append('  Hard/soft targets: '+', '.join(f'{target} {counts[target,"hard"]} hard + {counts[target,"soft"]} soft' for target in ['anc','der'])+'.')
  jobs=[json.loads(x) for x in (root/'design/jobs.jsonl').read_text().splitlines()] if (root/'design/jobs.jsonl').exists() else [];initial_jobs=[j['job'] for j in jobs if j['stage']=='input' and j.get('source') is None];monitors=[json.loads(x)['job'] for x in (root/'design/monitors.jsonl').read_text().splitlines()] if (root/'design/monitors.jsonl').exists() else [];lines.append(f'  Submitted chromosome prep arrays: {initial_jobs}; renewing monitor lineage: {monitors}.')
  p=root/'inputs/fsc_choice.json'
  if p.exists():q=H.read(p);lines.append(f'  Frozen FSC {q["model"]}: starting N={q["initial_haploid_N"]:,.0f} haploid copies; external point split={q["split_generations"]:,.0f} generations.')
 audit=EXT/'results/actual_input_audit_summary.json'
 if audit.exists():
  q=H.read(audit);lines+=['','Independent completed-input construction audits: '+', '.join(f'{x["pair"]} {x["chrom"]}: {x["SNPs"]:,} polarized SNPs/{x["haplotypes"]} haplotypes' for x in q['audited_chromosomes'])+'. All haps/block rows, polarized alleles, original called dosages, sample order, callable distances and maps passed. CoastChr01 native genealogy/mutation positions and alleles also passed. This validates construction, not demographic accuracy or sampler convergence.']
 lines+=['','Point-split sensitivity retains age-interval ambiguity exactly as North (point_pre/post/ambiguous). The median-only point comparison is separately labelled median_point_pre/post/equal. Neither is a joint origin posterior.','', 'Sources reused without methodological redesign: [Relate](https://doi.org/10.1038/s41588-019-0484-x), [author code](https://myersgroup.github.io/relate/), [iSAFE](https://doi.org/10.1038/nmeth.4606). Exact current North source and adaptations are frozen in design; source/input construction parity does not establish demographic adequacy.','', 'Tables and figures inventory: each pair/results/marker_observations.tsv, candidate_mutation_ages.tsv, ranked_marker_ages.tsv, prepost_support_summary.tsv, split_reference_intervals.tsv; each pair/figures/01_*_FST_ranked_ages_split_CIs and02_*_iSAFE_ranked_ages_split_CIs (PDF/SVG/PNG/TIFF after release).']
 text='\n'.join(lines)+'\n'
 for p in [EXT/'results/central_md_section.md',EXT/'README.md']:
  tmp=p.with_name(p.name+f'.{os.getpid()}.tmp');tmp.write_text(text);tmp.replace(p)
def tick():
 if H.stopped():return
 if (R/'results/completion.json').exists():return
 if H.dependency_hold():
  stages=['input','mask','initial','coalescence','markers','mapping','age','dating_report','final_report'];counts={s:len(list((R/'runs').glob(s+'_*/completion.json'))) for s in stages}
  H.write(R/'results/status.json',dict(state='user_requested_wait_for_new_South_FSC_point',completed=counts,windows=len(H.read(R/'design/windows.json')),FSC_init_frozen=False,all_scientific_stages_held=True,automatic_same_case_resume=True,time=time.time(),monitor=os.environ.get('SLURM_JOB_ID')));docs();return
 hold=R/'design/WAIT_FOR_FSC.json'
 if hold.exists():
  q=H.read(hold)
  if q['state']!='released':q.update(state='released',released_time=time.time());H.write(hold,q)
 bound=bind_fsc();windows=H.read(R/'design/windows.json');H.ensure('input',list(range(1,15)))
 ready_mask=[i for i in range(1,15) if H.done('input',i)]
 if ready_mask:H.ensure('mask',ready_mask)
 ready=[i for i in range(1,15) if H.done('mask',i)]
 if bound and ready:H.ensure('initial',ready)
 marker_ids=[w['task_id'] for w in windows if int(w['chrom'].split('_')[-1]) in ready]
 if marker_ids:H.ensure('markers',marker_ids)
 if all(H.done('markers',w['task_id']) for w in windows):construct_cases()
 if all(H.done('initial',i) for i in range(1,15)):H.ensure('coalescence',[1])
 if H.done('coalescence',1) and (R/'design/cases.json').exists():
  H.ensure('mapping',list(range(1,15)))
  if all(H.done('mapping',i) for i in range(1,15)):
   if H.ensure('age',list(range(1,len(H.cases())+1))):
    if H.ensure('dating_report',[1]) and read_splits():H.ensure('final_report',[1])
 stages=['input','mask','initial','coalescence','markers','mapping','age','dating_report','final_report'];counts={s:len(list((R/'runs').glob(s+'_*/completion.json'))) for s in stages}
 gate=H.read(R/'results/split_CI_gate.json') if (R/'results/split_CI_gate.json').exists() else None
 waiting_state='waiting_missing_validated_split_CIs' if gate and gate['state']=='waiting_missing_validated_split_CIs' else 'waiting_for_actual_split_CIs'
 state='complete' if counts['final_report'] else waiting_state if counts['dating_report'] else 'mutation_ages' if counts['mapping']==14 else 'pooled_coalescence' if counts['initial']==14 else 'input_and_genealogy_preparation' if bound else 'input_preparation_waiting_new_South_FSC_point'
 H.write(R/'results/status.json',dict(state=state,completed=counts,windows=len(windows),FSC_init_frozen=bound,concurrency_cap=None,time=time.time(),monitor=os.environ.get('SLURM_JOB_ID')));docs()
def main():
 global R,PAIR
 stage,PAIR=sys.argv[1:3];assert PAIR in ROOTS;R=EXT/PAIR;H.ROOT=R;H.PAIR=PAIR;H.verify()
 if H.stopped():return
 if stage in ['input','mask','initial','coalescence','markers','mapping','age','dating_report','final_report']:
  i=int(sys.argv[3]);d=H.directory(stage,i);d.mkdir(parents=True,exist_ok=True)
  if H.dependency_hold():
   job=os.environ.get('SLURM_ARRAY_JOB_ID',os.environ.get('SLURM_JOB_ID','manual'));task=os.environ.get('SLURM_ARRAY_TASK_ID')
   H.write(d/'dependency_wait.json',dict(job=job+'_'+task if task else job,time=time.time(),reason='Wait for user-requested new FSC point dependency;retry same case later'));return
  with (d/'lock').open('a') as lock:
   fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
   if H.done(stage,i):return
   if stage in ['input','mask','initial','coalescence','markers']:stage_native(stage,i)
   else:dict(mapping=mapping,age=age,dating_report=dating_report,final_report=final_report)[stage](i)
 elif stage=='tick':
  with (R/'design/controller.lock').open('a') as lock:
   try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
   except BlockingIOError:return
   tick()
 elif stage=='monitor':
  start=time.time()
  while time.time()-start<22*3600:
   if H.stopped() or (R/'results/completion.json').exists():return
   p=subprocess.run([sys.executable,'-I','-B',str(Path(__file__).resolve()),'tick',PAIR],capture_output=True,text=True)
   if p.returncode:H.append(R/'results/monitor_errors.jsonl',dict(time=time.time(),stderr=p.stderr[-6000:]))
   time.sleep(45)
  H.launch_monitor(after=os.environ.get('SLURM_JOB_ID'))
 else:raise ValueError(stage)
if __name__=='__main__':main()
