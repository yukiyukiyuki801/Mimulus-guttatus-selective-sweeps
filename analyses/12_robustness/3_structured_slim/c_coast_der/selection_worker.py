"""Separate copy (19 Nov 2026) of selection_worker.py: conditional selected histories on the user-selected joint
structure x selfing backgrounds. Only the frozen-background authorization check is replaced; sampler (v5), priors, lookback,
ladder, observation and Beagle phasing are unchanged. worker.prepare here supports selfing."""
from pathlib import Path
import json,sys,os,math,shutil,tempfile,subprocess,time,hashlib
import numpy as np
import csv
import worker
from observe import simulated
R=Path(__file__).resolve().parent.parent;SROOT=R/'selection';CLASSES=['NEUTRAL','HARD_100','SOFT_100','HARD_200','SOFT_200']
def atomic(p,v):worker.atomic(p,v)
def run_slim(defs,seed,script,out):
 cmd=[str(worker.SLIM),'-s',str(seed)]
 for k,v in defs.items():cmd+=['-d',f'{k}={v}']
 with (out/'forward.log').open('w') as f:subprocess.run(cmd+[str(R/'software'/script)],stdout=f,stderr=subprocess.STDOUT,check=True)

def observe_selected(raw,out,c,cfg,defs,mu,seed,position):
 import tskit,pyslim,msprime
 if not (out/'genotypes_full.npz').exists():
  ts=tskit.load(raw);alive=pyslim.individuals_alive_at(ts,0);nodes=[None]*len(cfg['sample_names']);rng=np.random.default_rng(seed+31)
  for j,s in enumerate(cfg['sampling']):
   available=[int(i) for i in alive if ts.individual(int(i)).metadata['subpopulation']==100+j]
   for idx,i in zip(s['sample_indices'],rng.choice(available,s['n_samples'],replace=False)):nodes[idx]=list(ts.individual(int(i)).nodes)
  assert all(v is not None for v in nodes);ts=ts.simplify([v for x in nodes for v in x],keep_input_roots=True);ts.dump(out/'sampled_uncompleted.trees')
  
  if any(t.num_roots>1 for t in ts.trees()):ts=pyslim.recapitate(ts,ancestral_Ne=cfg['root_scaled'],recombination_rate=defs['R'],random_seed=seed+1,model=msprime.StandardCoalescent())
  assert all(t.num_roots==1 for t in ts.trees())
  tables=ts.dump_tables();tables.nodes.time*=cfg['Q'];tables.mutations.time*=cfg['Q'];tables.time_units='generations';biological=tables.tree_sequence()
  # Same 732 overlay rule: remove selected-site neutral overlay; selected fixed alleles do not enter segregating-SNP scans.
  boundaries=sorted(set([0,position,position+1,550000]));rates=msprime.RateMap(position=boundaries,rate=[0. if a==position else mu for a in boundaries[:-1]]);neutral=msprime.sim_mutations(biological,rate=rates,model=msprime.BinaryMutationModel(),keep=False,random_seed=seed+2)
  pos=neutral.tables.sites.position.astype(np.int64);G=neutral.genotype_matrix().astype(np.int8);np.savez_compressed(out/'genotypes_full.npz',positions=pos,genotypes=G.reshape(len(G),len(cfg['sample_names']),2))
  # Sampled genealogy, not the full live-population checkpoint, is the retained scientific ancestry.
  biological.dump(out/'sampled_biological_ancestry.trees')
 simulated(c,cfg,out)

def existing_neutral_pool(prefix,out,cfg,r,mu,seed):
 import tskit,pyslim,msprime
 if out.exists():return
 ts=tskit.load(prefix)
 if any(t.num_roots>1 for t in ts.trees()):
  # Author recapitation construction, excluding empty placeholder populations from the simultaneous split.
  # Preserve original SLiM population-table indices for native reloading.
  dem=msprime.Demography.from_tree_sequence(ts)
  for pop in dem.populations:pop.initial_size=1.0
  used=sorted(set(int(x) for x in ts.tables.nodes.population if x>=0))
  root_times={ts.node(n).time for tree in ts.trees() for n in tree.roots};assert len(root_times)==1
  recap_time=root_times.pop();name='standing_pool_ancestral'
  dem.add_population(name=name,initial_size=cfg['root_scaled'])
  dem.add_population_split(np.nextafter(recap_time,2*recap_time),derived=[dem.populations[i].name for i in used],ancestral=name)
  ts=pyslim.recapitate(ts,demography=dem,recombination_rate=r*cfg['Q'],random_seed=seed+401,model=msprime.StandardCoalescent())
 assert all(t.num_roots==1 for t in ts.trees())
 tick=int(ts.metadata['SLiM']['tick'])
 model=msprime.SLiMMutationModel(type=1,slim_generation=tick)
 ts=msprime.sim_mutations(ts,rate=msprime.RateMap(position=[0,250000,300000,550000],rate=[0,mu*cfg['Q'],0]),model=model,random_seed=seed+402,keep=False,discrete_genome=True)
 ts.dump(out)
 atomic(out.parent/'standing_pool_QA.json',dict(state='complete',pool_mutations=ts.num_mutations,pool_sites=ts.num_sites,mu=mu,Q=cfg['Q'],candidate_region=[250000,300000],single_origin_filter='exactly_one_extant_mutation_at_site',full_root_recapitation=True))

def run(index):
 from concurrent.futures import ThreadPoolExecutor
 c=json.loads((SROOT/'cases.json').read_text())[index];classes=CLASSES if c.get('compare_windows',False) and not (R/'design/selected_window.json').exists() and not (R/'design/STOP_200_GENERATION.json').exists() else ['NEUTRAL']+[typ+'_'+str(json.loads((R/'design/selected_window.json').read_text())['selected_max_age']) for typ in ['HARD','SOFT']];family=SROOT/'runs'/f'family_{index:05d}';family.mkdir(parents=True,exist_ok=True);started=time.time()
 if (family/'status.json').exists() and json.loads((family/'status.json').read_text()).get('state')=='complete':return
 frozen=json.loads((SROOT/f'{c["group"]}.frozen.json').read_text());cfg=frozen['config'];assert frozen.get('user_selected_background')  # background chosen by the joint structure x selfing fit, user-approved 2026-11-19
 assert hashlib.sha256(json.dumps(cfg,sort_keys=True).encode()).hexdigest()==frozen['config_sha256']
 Q=cfg['Q'];lookback=150000;cfg=dict(cfg,simulation_start_generations=max(lookback+2*Q,cfg['structure_onset_generations'],cfg['history']['backward_epochs'][-1]['age_generations']))
 cfg,defs,r,mu=worker.prepare(c,family,cfg);end=defs['END_TICK'];lo=end-round(lookback/Q);setup=lo-1;assert setup>=2
 demog=family/'demography.eidos';demog.write_text(demog.read_text()+'''\nfunction (float) cladeFrequency(integer group, object<Mutation> muts) {\n if (group!=1) return rep(0.0,size(muts));\n return sim.mutationFrequencies(NULL,muts);\n}\n''')
 defs.update(SETUP_TICK=setup);base_defs=dict(defs);atomic(family/'parameters_marker.json',dict(end_tick=end,setup_tick=setup,lookback_generations=lookback,sampler='existing_neutral_soft_v5',parallel_native_branches=4))
 atomic(family/'status.json',dict(state='neutral_prefix',group=c['group'],seed=c['seed'],Q=Q,config_sha256=frozen['config_sha256']))
 if not (family/'shared_setup.trees').exists():run_slim(defs,c['seed'],'selected_prefix.slim',family)
 pool_path=family/'standing_pool_setup.trees';existing_neutral_pool(family/'shared_setup.trees',pool_path,cfg,r,mu,c['seed'])
 # Denser immutable neutral snapshots reduce replay, with conservative per-family scratch sizing.
 span=end-lo+1;coarse_step=max(1,round(2000/Q));dense_step=max(1,round(400/Q))
 prefix_bytes=pool_path.stat().st_size
 estimated_budget=4*1024**3
 budget_step=max(1,math.ceil(span*max(prefix_bytes,1024**2)*1.5/estimated_budget))
 ladder_step=min(coarse_step,max(dense_step,budget_step))
 atomic(family/'replay_settings.json',dict(ladder_step_ticks=ladder_step,ladder_step_generations=ladder_step*Q,previous_step_ticks=coarse_step,prefix_bytes=prefix_bytes,scratch_target_bytes=estimated_budget,scratch_estimate_only=True,frequency_calculation='native_all_population',neutral_loss_continuation=False))
 jobs=[]
 for _branch,cls in enumerate(classes):
  j=0 if cls=='NEUTRAL' else 1 if cls.startswith('HARD') else 2
  out=family/cls;out.mkdir(exist_ok=True)
  if (out/'status.json').exists() and json.loads((out/'status.json').read_text()).get('state')=='complete':continue
  br=np.random.default_rng(c['seed']+j*10007);contract=cfg['contract'];age_max=100 if cls.endswith('_100') else 200 if cls.endswith('_200') else cfg['contract']['fixation_age_generations_uniform'][1];s=0. if cls=='NEUTRAL' else float(np.exp(br.uniform(*np.log(contract['s_log_uniform']))));f0=float(br.uniform(*contract['standing_f0_uniform']['band05'])) if 'SOFT' in cls else 0.;tau=float(br.uniform(0,age_max));age_ticks=min(int(math.floor(age_max/Q)),int(round(tau/Q)));fix_target=end;kwin=int(math.floor(age_max/Q))+1;sub=5;pos=int(br.integers(sub*50000,(sub+1)*50000));seed=c['seed']+j*10007
  assert lo<fix_target;payload=dict(group=c['group'],variant=c['variant'],family=index,cls=cls,s_genic_unscaled=s,s_homozygote_unscaled=2*s,f0_requested=f0,tau_requested_generations=None,tau_unused_rng_draw_generations=tau,tau_realized_generations=None,fixation_window_ticks=kwin,fixation_age_max_generations=age_max,fixation_acceptance='any_grid_tick_within_contract_window',Q=Q,position=pos,subwindow=sub,lookback_generations=lookback,mu=mu,r=r,seed=seed,config_sha256=frozen['config_sha256'],sampler='existing_neutral_soft_v5',pilot_durations=30,onset_margin_quantiles=[.005,.995],onset_margin_multipliers=[.8,1.2])
  payload['fixation_condition_applies']=cls!='NEUTRAL';atomic(out/'parameters.json',payload);jobs.append((j,cls,out,payload,fix_target,seed,s,f0,pos))
 atomic(family/'status.json',dict(state='parallel_conditioning',group=c['group'],family=index,seed=c['seed'],sampler='existing_neutral_soft_v5',native_workers=min(4,int(os.environ.get('SLURM_CPUS_PER_TASK','4')))))
 def forward(job):
  j,cls,out,payload,fix_target,seed,s,f0,pos=job;t0=time.time()
  if not (out/'forward_start.json').exists():atomic(out/'forward_start.json',dict(started_at=t0))
  if not (out/'accepted.trees').exists():
   scratch=shared_scratch
   attempts=list(csv.DictReader((out/'attempts.tsv').open(),delimiter='\t')) if (out/'attempts.tsv').exists() else []
   offset=max([int(a['attempt']) for a in attempts]+[0]);durations=[int(a['fix_tick'])-int(a['onset_tick']) for a in attempts if a['outcome']=='fixed_too_early']
   assert offset<20000,('conditioning_budget_exhausted_keep_original_draw',offset)
   bp=dict(base_defs,OUT=json.dumps(str(out)),SCRATCH=json.dumps(scratch),MODE=json.dumps('NEUTRAL' if cls=='NEUTRAL' else 'SOFT' if 'SOFT' in cls else 'HARD'),S=s*Q,F0=f0,POS=pos,F0_MAX=cfg['contract']['standing_f0_uniform']['band05'][1],KWIN=payload['fixation_window_ticks'],FIX_TARGET_TICK=end,TARGET_GROUP=1,BASE_SEED=seed,MAX_ATTEMPTS=20000,NPILOT=30,ATTEMPT_OFFSET=offset,DURS_SEED=('c('+','.join(map(str,durations))+')') if durations else 'integer(0)',SHARED_LADDER='T',LADDER_STEP=ladder_step,ONSET_LO=lo,ONSET_HI=fix_target-1,SHARED_PATH=json.dumps(str(pool_path)),CANDIDATE_MU=mu*Q)
   run_slim(bp,seed,'selected_branch.slim',out)
   term=(out/'termination.txt').read_text().strip();assert term=='accepted',('conditioning_not_completed_preserve_draw',term,payload)
  if cls=='NEUTRAL':payload['tau_realized_generations']=0
  tokens=(out/'events.tsv').read_text().strip().split('\t');ev=dict(zip(tokens[::2],tokens[1::2])) if cls!='NEUTRAL' else {}
  if cls!='NEUTRAL':
   assert end-payload['fixation_window_ticks']+1<=int(float(ev['fix_tick']))<=end and float(ev['final_target_frequency'])==1;payload['tau_realized_generations']=(end-int(float(ev['fix_tick'])))*Q;assert int(float(ev['selection_start_tick']))<int(float(ev['fix_tick']))
   if cls.startswith('HARD'):assert ev['onset_tick']==ev['selection_start_tick']
   else:
    assert 0<float(ev['f0_realized'])<=max(cfg['contract']['standing_f0_uniform']['band05'][1],1/int(ev['standing_total_copies']))
    assert abs(int(ev['standing_realized_copies'])-int(ev['standing_target_copies']))<=1
    assert int(ev['selected_origin_tick'])<int(ev['selection_start_tick'])
    payload['position']=int(ev['selected_position']);payload['f0_realized']=int(ev['standing_realized_copies'])/int(ev['standing_total_copies']);payload['standing_implementation']='existing_neutral_variant_copy_count_matched'
    atomic(out/'parameters.json',payload)
  
  if not (out/'forward_complete.json').exists():atomic(out/'forward_complete.json',dict(events=ev,native_seconds=time.time()-t0))
  return job,ev
 # Separate process-local RNGs and checkpoints: use allocated cores for native histories, not extra phasing threads.
 observation_only=bool(jobs) and all((job[2]/'accepted.trees').exists() for job in jobs)
 if observation_only:
  completed=[forward(job) for job in jobs]
 else:
  with tempfile.TemporaryDirectory(prefix=f'ch4_shared_ladder_{index}_',dir=os.environ.get('SLURM_TMPDIR','/tmp')) as shared_scratch:
   ladder=family/'neutral_ladder';ladder.mkdir(exist_ok=True)
   build=dict(base_defs,OUT=json.dumps(str(ladder)),SCRATCH=json.dumps(shared_scratch),MODE=json.dumps('NEUTRAL'),S=0.,F0=0.,POS=275000,F0_MAX=cfg['contract']['standing_f0_uniform']['band05'][1],KWIN=1,FIX_TARGET_TICK=end,TARGET_GROUP=1,BASE_SEED=c['seed'],MAX_ATTEMPTS=1,NPILOT=30,WRITE_SHARED_LADDER='T',LADDER_STEP=ladder_step,ONSET_LO=lo,ONSET_HI=end-1,SHARED_PATH=json.dumps(str(pool_path)),CANDIDATE_MU=mu*Q)
   atomic(family/'status.json',dict(state='shared_neutral_ladder',group=c['group'],family=index))
   ladder_started=time.time();run_slim(build,c['seed'],'selected_branch.slim',ladder);atomic(ladder/'timing.json',dict(native_seconds=time.time()-ladder_started))
   assert (Path(shared_scratch)/f'ladder_{lo-1}.trees').exists()
   if any(job[1]=='NEUTRAL' for job in jobs):
    out=family/'NEUTRAL';shutil.copy2(ladder/'accepted.trees',out/'accepted.trees');(out/'events.tsv').write_text('mode\tNEUTRAL');(out/'termination.txt').write_text('accepted')
   (ladder/'accepted.trees').unlink(missing_ok=True)
   atomic(family/'status.json',dict(state='parallel_conditioning',group=c['group'],family=index,sampler='existing_neutral_soft_v5',shared_neutral_ladder=True))
   atomic(family/'setup_timing.json',dict(seconds=time.time()-started,shared_by_windows=[100,200]));
   with ThreadPoolExecutor(max_workers=min(4,int(os.environ.get('SLURM_CPUS_PER_TASK','4')))) as pool:completed=list(pool.map(forward,jobs))
 # Match the existing empirical Beagle settings; phase outputs serially after native workers have finished.
 for job,ev in completed:
  j,cls,out,payload,fix_target,seed,s,f0,pos=job;atomic(family/'status.json',dict(state='observation',cls=cls,group=c['group'],family=index))
  obs_started=time.time();observe_selected(out/'accepted.trees',out,c,cfg,base_defs,mu,c['seed'],payload['position']);atomic(out/'observation_timing.json',dict(seconds=time.time()-obs_started));atomic(out/'status.json',dict(state='complete',**payload,events=ev));(out/'accepted.trees').unlink(missing_ok=True);(out/'sampled_uncompleted.trees').unlink(missing_ok=True)
 assert all((family/cls/'status.json').exists() and json.loads((family/cls/'status.json').read_text()).get('state')=='complete' for cls in classes)
 (family/'shared_setup.trees').unlink(missing_ok=True);pool_path.unlink(missing_ok=True);atomic(family/'status.json',dict(state='complete',group=c['group'],family=index,classes=classes,config_sha256=frozen['config_sha256'],sampler='existing_neutral_soft_v5',restart_elapsed_seconds=time.time()-started,completion_mode='observation_only_reuse_accepted' if observation_only else 'forward_and_observation',selected_fixation_window=classes[-1].split('_')[-1]))

if __name__=='__main__':run(int(sys.argv[1]))
