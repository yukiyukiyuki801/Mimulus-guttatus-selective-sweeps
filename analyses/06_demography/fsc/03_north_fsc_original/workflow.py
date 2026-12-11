#!/usr/bin/env python3
"""Independent FSC27 North restart; immutable inputs and same-seed resource recovery."""
from pathlib import Path
import csv, fcntl, hashlib, importlib.util, json, math, os, re, shlex, shutil
import subprocess, sys, time, traceback
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT.parent
SOURCE=BASE/'selection_scans/slim_north_demography_four_models_q100_20261106'
SELF=Path(__file__).resolve()
PY=BASE/'tools/coast_demography_env/bin/python'
FSC=BASE/'tools/fsc27_env/bin/fsc27093'
CONFIGS=[f'{model}_N{epochs}' for epochs in [2,3] for model in ['SI','IM','AM','SC']]
ACTIVE={'RUNNING','PENDING','CONFIGURING','COMPLETING','SUSPENDED','REQUEUED','RESIZING'}
WORKER_CPUS=30
FSC_BATCHES=30

def read(p):return json.loads(Path(p).read_text())
def write(p,obj):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 t=p.with_name(p.name+f'.{os.getpid()}.tmp');t.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n');t.replace(p)
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for c in iter(lambda:f.read(8*1024*1024),b''):h.update(c)
 return h.hexdigest()
def cmd(args,**kw):return subprocess.check_output([str(x) for x in args],text=True,stderr=subprocess.STDOUT,**kw)
def tsv(p,rows):
 if not rows:return
 keys=list(dict.fromkeys(k for r in rows for k in r))
 with open(p,'w') as f:
  w=csv.DictWriter(f,keys,delimiter='\t');w.writeheader();w.writerows(rows)
def obs(p,fs):
 p.write_text('1 observations\n2 20 20\n'+' '.join(f'{v:.12g}' for v in fs.ravel())+'\n')
def readfs(p):
 lines=p.read_text().splitlines();assert lines[1].split()==['2','20','20']
 return np.fromstring(' '.join(lines[2:]),sep=' ').reshape(21,21)
def seed(key):return 1+int(hashlib.sha256(('north_fsc_20261107_'+key).encode()).hexdigest()[:12],16)%999999
def config_name(c):return c.split('_')[0],int(c[-1])

def make_model(config):
 model,epochs=config_name(config)
 params=[]
 def p(n,lo,hi,integer=False,dist='logunif',dependent=False):
  params.append(f'{int(integer)} {n} {dist} {lo} {hi} output '+('ParamInRange' if dependent else 'bounded'))
 # haploid gene-copy sizes; all epochs and root have the same search bounds.
 for group in ['A','D']:
  for j in range(epochs):p(f'N{group}{j}',200,20000000,True)
 p('NROOT',200,20000000,True)
 p('TSPLIT',1000,5000000,True)
 for group in ['A','D']:
  # Define older changes first so dependent upper bounds are always already defined.
  for j in reversed(range(1,epochs)):
   p(f'T{group}{j}',1,'TSPLIT' if j==epochs-1 else f'T{group}{j+1}',True,dependent=True)
 if model!='SI':
  if model in ['AM','SC']:p('TFLOW',1,'TSPLIT',True,dependent=True)
  p('TMCHANGE',1,'TSPLIT' if model=='IM' else 'TFLOW',True,dependent=True) if model!='AM' else p('TMCHANGE','TFLOW','TSPLIT',True,dependent=True)
  # ma: backwards A->D, hence forward D->A. md is forward A->D.
  for epoch in ['YOUNG','OLD']:
   for group in ['A','D']:p(f'M{group}_{epoch}',1e-8,1e-3)
 matrices=['0 0\n0 0'] if model=='SI' else ['0 MA_YOUNG\nMD_YOUNG 0','0 MA_OLD\nMD_OLD 0','0 0\n0 0']
 # SC starts with flow; AM starts isolated and enters old flow backwards at TFLOW.
 if model=='AM':matrices=[matrices[2],matrices[0],matrices[1]]
 events=[]
 for group,idx in [('A',0),('D',1)]:
  for j in range(1,epochs):events.append(f'T{group}{j} {idx} {idx} 0 N{group}{j} 0 keep absoluteResize')
 if model=='IM':events.append('TMCHANGE 0 0 0 1 0 1')
 if model=='AM':events+=['TFLOW 0 0 0 1 0 1','TMCHANGE 0 0 0 1 0 2']
 if model=='SC':events+=['TMCHANGE 0 0 0 1 0 1','TFLOW 0 0 0 1 0 2']
 events.append(f'TSPLIT 1 0 1 NROOT 0 {0 if model=="SI" else 2 if model!="AM" else 0} absoluteResize')
 tpl='// FSC27; sample 0 ancestral, sample 1 derived; N are haploid gene copies\n2 samples to simulate :\n//Deme sizes\nNA0\nND0\n//Sample sizes\n20\n20\n//Growth rates\n0\n0\n//Migration matrices\n'+str(len(matrices))+'\n'
 for i,matrix in enumerate(matrices):tpl+=f'//Matrix {i}\n{matrix}\n'
 tpl+='//Events (FSC sorts by time); keep preserves the current migration matrix\n'+str(len(events))+' historical events\n'+'\n'.join(events)+'\n//Independent loci\n1 0\n//Linkage blocks\n1\n//Data\nFREQ 1 0 1.5e-8 OUTEXP\n'
 est='// Search specifications for ML optimization; not Bayesian priors\n[PARAMETERS]\n'+'\n'.join(params)+'\n[COMPLEX PARAMETERS]\n'
 d=ROOT/'design/models'/config;d.mkdir(parents=True,exist_ok=True)
 (d/'north.tpl').write_text(tpl);(d/'north.est').write_text(est)
 return dict(config=config,model=model,Ne_epochs_per_clade=epochs,active_migration_epochs=0 if model=='SI' else 2,n_parameters=len(params))

def prepare():
 if (ROOT/'inputs/completion.json').exists():return
 spec=importlib.util.spec_from_file_location('source_observables',SOURCE/'software/observables.py')
 ob=importlib.util.module_from_spec(spec);spec.loader.exec_module(ob)
 blocks=read(SOURCE/'inputs/eligible_blocks.json')
 totals={r:np.zeros((21,21)) for r in ['fit','heldout']};arrays=[];rows=[];hashes={}
 for b in blocks:
  d=SOURCE/f'inputs/blocks/block_{b["id"]:04d}'
  path=d/'observation.npz';data=np.load(path);g=data['genotypes']
  g,keep=ob.ascertain(g);assert keep.all(),b['id']
  assert len(np.unique(data['positions']))==len(g)
  _,fs=ob.sfs(g);old=np.load(d/'summaries.npz')['folded']
  assert np.allclose(fs,old,rtol=1e-11,atol=1e-8),b['id']
  assert abs(fs.sum()-b['callable_sites'])<1e-6
  totals[b['role']]+=fs;arrays.append(fs);hashes[str(path)]=sha(path)
  rows.append(dict(id=b['id'],role=b['role'],chrom=b['chrom'],start0=b['start0'],end0=b['end0'],callable_sites=len(g),genotype_sha256=hashes[str(path)]))
 for role,fs in totals.items():obs(ROOT/f'inputs/{role}_MSFS.obs',fs)
 np.savez_compressed(ROOT/'inputs/block_sfs.npz',spectra=np.stack(arrays),ids=[b['id'] for b in blocks],roles=[b['role'] for b in blocks])
 tsv(ROOT/'inputs/blocks.tsv',rows)
 frozen=['inputs/eligible_blocks.json','design/input_identity.json','software/observables.py']
 for f in frozen:hashes[str(SOURCE/f)]=sha(SOURCE/f)
 write(ROOT/'design/source_hashes.json',hashes)
 model_rows=[make_model(c) for c in CONFIGS];tsv(ROOT/'design/models.tsv',model_rows)
 metrics={role:ob.scalar_summaries(fs,round(fs.sum())) for role,fs in totals.items()}
 rng=np.random.default_rng(2026110719);fitarr=np.stack([a for a,b in zip(arrays,blocks) if b['role']=='fit'])
 holdarr=np.stack([a for a,b in zip(arrays,blocks) if b['role']=='heldout'])
 metric_intervals={}
 for role,arr in [('fit',fitarr),('heldout',holdarr)]:
  sim=[]
  for _ in range(1000):
   fs=arr[rng.integers(len(arr),size=len(arr))].sum(0);sim.append(ob.scalar_summaries(fs,round(fs.sum())))
  metric_intervals[role]={k:np.quantile([r[k] for r in sim],[.025,.975]).tolist() for k in ['pi_A','pi_D','dxy','hudson_Fst']}
 write(ROOT/'inputs/completion.json',dict(blocks=len(blocks),roles={r:sum(b['role']==r for b in blocks) for r in totals},metrics=metrics,observed_block_bootstrap_95=metric_intervals,all_projection_parities_pass=True,models=model_rows))
 write(ROOT/'design/input_hashes.json',{str(p):sha(p) for p in [ROOT/'inputs/fit_MSFS.obs',ROOT/'inputs/heldout_MSFS.obs',ROOT/'inputs/block_sfs.npz']})

def status_path(case):return ROOT/'cases'/case['key']/'completion.json'
def add_cases(cases):
 current=read(ROOT/'design/cases.json') if (ROOT/'design/cases.json').exists() else []
 keys={c['key'] for c in current}
 for case in cases:
  if case['key'] not in keys:
   case.update(index=len(current)+1,seed=seed(case['key']));current.append(case);keys.add(case['key'])
 write(ROOT/'design/cases.json',current);return current
def case(config,stage,num,**kw):return dict(key=f'{stage}/{config}/{num:04d}',config=config,stage=stage,replicate=num,**kw)
def simple_result(path):
 with open(path) as f:r=list(csv.DictReader(f,delimiter='\t'))[-1]
 return {k:float(v) for k,v in r.items() if k and v}
def run_fsc(args,cwd,log):
 with open(log,'w') as f:
  p=subprocess.run([str(FSC)]+[str(x) for x in args],cwd=cwd,stdout=f,stderr=subprocess.STDOUT)
 if p.returncode!=0:raise RuntimeError(f'FSC exit {p.returncode}: {log}')
 return p

def worker(index):
 os.environ.update(OMP_NUM_THREADS=str(WORKER_CPUS),OMP_THREAD_LIMIT=str(WORKER_CPUS),OMP_WAIT_POLICY='PASSIVE',GOMP_SPINCOUNT='0',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
 cases=read(ROOT/'design/cases.json');c=cases[index-1];assert c['index']==index
 d=ROOT/'cases'/c['key'];d.mkdir(parents=True,exist_ok=True)
 with open(d/'worker.lock','w') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  if status_path(c).exists():return
  for p,h in read(ROOT/'design/input_hashes.json').items():assert sha(p)==h,f'Changed input {p}'
  attempt=int(os.environ.get('FSC_ATTEMPT','0'));work=d/f'attempt_{attempt:02d}'
  if work.exists():
   if (work/'running.json').exists():write(work/'previous_interruption.json',read(work/'running.json'))
  work.mkdir(exist_ok=True);write(work/'running.json',dict(seed=c['seed'],case=c,start=time.time(),job=os.environ.get('SLURM_JOB_ID')))
  started=time.time();stage=c['stage'];model=ROOT/'design/models'/c['config']
  source_obs=ROOT/f'inputs/bootstrap/{c["bootstrap"]:04d}_MSFS.obs' if 'bootstrap' in c else ROOT/'inputs/fit_MSFS.obs'
  shutil.copyfile(source_obs,work/'north_MSFS.obs')
  args=['-n',c['n'],'-m','--multiSFS','--foldedSFS','-s0','-x','-q','-C','0.000001','-r',c['seed'],'-c',str(WORKER_CPUS),'-B',str(FSC_BATCHES)]
  if stage in ['start','refine','bootstrap','bootrefine']:
   for ext in ['tpl','est']:shutil.copyfile(model/f'north.{ext}',work/f'north.{ext}')
   args+=['-t','north.tpl','-e','north.est','-M','-L',c['loops']]
   if 'init' in c:
    shutil.copyfile(c['init'],work/'initial.pv');args+=['--initValues','initial.pv']
   run_fsc(args,work,work/'console.log')
   best=work/'north/north.bestlhoods';r=simple_result(best)
   assert np.isfinite(r['MaxEstLhood']) and np.isfinite(r['MaxObsLhood'])
   pv=work/'north/north.pv';par=work/'north/north_maxL.par';assert pv.exists() and par.exists()
   result=dict(case=c,parameters=r,pv=str(pv),par=str(par),elapsed_seconds=time.time()-started,work=str(work),worker_cpus=WORKER_CPUS,FSC_batches=FSC_BATCHES)
  else:
   # Native, same-seed zero-only likelihood probe recovers the polymorphic mass.
   shutil.copyfile(c['par'],work/'north.par');args+=['-i','north.par']
   run_fsc(args,work,work/'console.log')
   q=readfs(work/'north/north_MSFS.txt');native=float((work/'north/north.lhoods').read_text().split()[-1])
   probe=work/'monomorphic_probe';probe.mkdir(exist_ok=True)
   shutil.copyfile(work/'north.par',probe/'north.par');zero=np.zeros((21,21));zero[0,0]=1000000;obs(probe/'north_MSFS.obs',zero)
   run_fsc(args,probe,probe/'console.log')
   llzero=float((probe/'north/north.lhoods').read_text().split()[-1]);poly=-np.expm1(math.log(10)*llzero/1000000)
   assert 0<poly<1 and abs(q.sum()-1)<1e-5
   # Floors in FSC's text output are retained for likelihood parity, normalized for metrics.
   p=q*poly;p[0,0]=1-poly
   observed=readfs(work/'north_MSFS.obs');positive=observed>0
   ll=float(np.sum(observed[positive]*np.log10(p[positive])))
   # .lhoods rounds to 5 decimal places; text q values have finite precision.
   assert abs(ll-native)<max(.05,abs(native)*2e-6),(ll,native,poly)
   p=p/p.sum();np.savez_compressed(d/'expected.npz',probability=p,conditional=q)
   held=readfs(ROOT/'inputs/heldout_MSFS.obs');mask=held>0
   result=dict(case=c,log10_likelihood=native,heldout_log10_likelihood=float((held[mask]*np.log10(p[mask])).sum()),polymorphic_probability=poly,zero_probe_log10_likelihood=llzero,reconstruction_error=ll-native,elapsed_seconds=time.time()-started,work=str(work),worker_cpus=WORKER_CPUS,FSC_batches=FSC_BATCHES)
  write(status_path(c),result)

def launch(indices,memory=2048,minutes=240,attempt=0,migration_override=False):
 if not indices:return
 assert not (ROOT/'design/USER_STOPPED.json').exists(),'User stopped'
 assert migration_override or not (ROOT/'design/CORE_MIGRATION_IN_PROGRESS.json').exists(),'Scheduling migration in progress'
 if migration_override:assert read(ROOT/'design/core30_transition_20261108/native_thread_fixture/completion.json')['passed']
 # This is an array without a % concurrency cap.
 array=','.join(str(i) for i in indices)
 args=['sbatch','--parsable','--account=coughlan','--partition=day,ycga,scavenge','--requeue',f'--cpus-per-task={WORKER_CPUS}',f'--mem={memory}M',f'--time={minutes}',f'--array={array}',f'--job-name=nfsc27_worker',f'--output={ROOT}/logs/worker_%A_%a.out',f'--error={ROOT}/logs/worker_%A_%a.err',f'--export=ALL,FSC_ATTEMPT={attempt},OMP_NUM_THREADS={WORKER_CPUS},OMP_THREAD_LIMIT={WORKER_CPUS},OMP_WAIT_POLICY=PASSIVE,GOMP_SPINCOUNT=0,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1','--wrap',f'exec {PY} -B {SELF} worker "$SLURM_ARRAY_TASK_ID"']
 jid=cmd(args).strip().split(';')[0]
 jobs=read(ROOT/'design/jobs.json') if (ROOT/'design/jobs.json').exists() else []
 jobs.append(dict(job=jid,indices=indices,memory_mb=memory,minutes=minutes,attempt=attempt,submitted=time.time(),worker_cpus=WORKER_CPUS,FSC_batches=FSC_BATCHES))
 write(ROOT/'design/jobs.json',jobs)
def submit_monitor():
 # A one-core lab-priority monitor must not wait behind the normal-QoS CPU quota.
 jid=cmd(['sbatch','--parsable','--account=prio_coughlan','--qos=prio_coughlan','--partition=priority','--cpus-per-task=1','--mem=1024M','--time=23:00:00','--job-name=nfsc27_monitor',f'--output={ROOT}/logs/monitor_%j.out','--wrap',f'exec {PY} -B {SELF} monitor']).strip().split(';')[0]
 write(ROOT/'design/monitor_submission.json',dict(job=jid,submitted=time.time()));return jid

def recover():
 # Preparation is also a recoverable case, not an unmonitored dependency.
 submission=ROOT/'design/submission.json'
 if submission.exists() and not (ROOT/'inputs/completion.json').exists():
  initial=read(submission);prep=initial.get('prepare_attempt',dict(job=initial['prepare'],memory_mb=4096,minutes=120))
  live={x.strip() for x in cmd(['squeue','-h','-o','%i','-j',prep['job']]).splitlines()}
  if prep['job'] not in live:
   raw=cmd(['sacct','-X','-n','-P','-j',prep['job'],'--format=JobID,State,ExitCode'])
   row=next((x.split('|') for x in raw.splitlines() if x.split('|')[0]==prep['job']),None)
   if row:
    state=row[1].split()[0].rstrip('+');memory=prep['memory_mb'];minutes=prep['minutes']
    if state=='OUT_OF_MEMORY':memory*=2
    elif state=='TIMEOUT':minutes*=2
    elif state not in ['PREEMPTED','NODE_FAIL','BOOT_FAIL','REVOKED']:state=None
    if state:
     jid=cmd(['sbatch','--parsable','--account=coughlan','--partition=day,ycga','--cpus-per-task=1',f'--mem={memory}M',f'--time={minutes}','--job-name=nfsc27_prepare',f'--output={ROOT}/logs/prepare_%j.out','--wrap',f'exec {PY} -B {SELF} prepare']).strip().split(';')[0]
     initial['prepare_attempt']=dict(job=jid,memory_mb=memory,minutes=minutes,previous=prep,evidence=row);write(submission,initial)
    elif row[1].split()[0] not in ACTIVE:
     write(ROOT/'results/preparation_error.json',dict(job=prep['job'],state=row[1],exit=row[2],message='Preparation requires code/input diagnosis; resources not blindly raised.'))
 jobs=read(ROOT/'design/jobs.json') if (ROOT/'design/jobs.json').exists() else []
 if not jobs:return
 queue={x.split('|')[0] for x in cmd(['squeue','-u','ps2327','-h','-r','-o','%i|%T']).splitlines()}
 cases=read(ROOT/'design/cases.json');latest={}
 for j in jobs:
  for i in j['indices']:latest[i]=j
 groups={};errors=[]
 ids=','.join(sorted({j['job'] for j in latest.values()}))
 accounting={}
 for line in cmd(['sacct','-X','-n','-P','-j',ids,'--format=JobID,State,ExitCode,ElapsedRaw,MaxRSS']).splitlines():
  a=line.split('|')
  if len(a)>=5:accounting[a[0]]=a
 for i,j in latest.items():
  if status_path(cases[i-1]).exists():continue
  jid=f'{j["job"]}_{i}'
  if jid in queue:continue
  a=accounting.get(jid)
  if not a:continue
  state=a[1].split()[0].rstrip('+')
  if state in ACTIVE:continue
  mem,minutes=j['memory_mb'],j['minutes'];attempt=j['attempt']+1
  if state=='TIMEOUT':minutes=min(10080,max(minutes+60,minutes*2))
  elif state=='OUT_OF_MEMORY':mem=min(131072,mem*2)
  elif state in ['PREEMPTED','NODE_FAIL','BOOT_FAIL','REVOKED']:pass
  else:
   errors.append(dict(index=i,job=jid,state=state,exit=a[2],case=cases[i-1]['key'],message='Non-resource failure: inspect code/logs; no blind retry.'));continue
  if (state=='TIMEOUT' and minutes==j['minutes']) or (state=='OUT_OF_MEMORY' and mem==j['memory_mb']):
   errors.append(dict(index=i,job=jid,state=state,message='Feasible configured resource ceiling reached'));continue
  groups.setdefault((mem,minutes,attempt),[]).append(i)
 for (mem,minutes,attempt),indices in groups.items():launch(indices,mem,minutes,attempt)
 write(ROOT/'results/execution_errors.json',errors)

def completed(cases,stage,config=None):
 return [read(status_path(c)) for c in cases if c['stage']==stage and (config is None or c['config']==config) and status_path(c).exists()]
def ensure_new(new):
 allcases=add_cases(new);want={x['key'] for x in new}
 known={i for j in (read(ROOT/'design/jobs.json') if (ROOT/'design/jobs.json').exists() else []) for i in j['indices']}
 launch([c['index'] for c in allcases if c['key'] in want and c['index'] not in known and not status_path(c).exists()])
def metric_func():
 spec=importlib.util.spec_from_file_location('ob',SOURCE/'software/observables.py');ob=importlib.util.module_from_spec(spec);spec.loader.exec_module(ob);return ob.scalar_summaries

def summarize_initial():
 cases=read(ROOT/'design/cases.json');rows=[]
 for c in cases:
  if c['stage'] not in ['start','refine'] or not status_path(c).exists():continue
  r=read(status_path(c));rows.append(dict(config=c['config'],stage=c['stage'],replicate=c['replicate'],seconds=r['elapsed_seconds'],**r['parameters']))
 tsv(ROOT/'results/optimization_starts.tsv',rows)

def evaluate_finalists():
 cases=read(ROOT/'design/cases.json');metrics=metric_func();inputdata=read(ROOT/'inputs/completion.json');summaries=[];choices={}
 modelinfo={x['config']:x for x in inputdata['models']};allrows=[]
 for config in CONFIGS:
  refs=completed(cases,'refine',config);candidates=[]
  for rank,r in enumerate(refs,1):
   evals=[read(status_path(c)) for c in cases if c['stage']=='score' and c['config']==config and c['parent_key']==r['case']['key']]
   likelihoods=[x['log10_likelihood'] for x in evals];predictions=[np.load(ROOT/'cases'/x['case']['key']/'expected.npz')['probability'] for x in evals]
   mean=float(np.mean(likelihoods));sd=float(np.std(likelihoods,ddof=1));se=sd/math.sqrt(len(evals))
   pred=np.mean(predictions,axis=0);m=metrics(pred,1)
   candidates.append(dict(ref=r,mean=mean,sd=sd,se=se,pred=pred,metrics=m,held=float(np.mean([x['heldout_log10_likelihood'] for x in evals]))))
  candidates.sort(key=lambda r:r['mean'],reverse=True);best=candidates[0]
  near=[r for r in candidates if best['mean']-r['mean']<=max(2,3*math.sqrt(best['se']**2+r['se']**2))]
  stable=len(near)>=3
  point={k:v for k,v in best['ref']['parameters'].items() if k not in ['MaxEstLhood','MaxObsLhood']}
  root=ROOT/'results/models'/config;root.mkdir(parents=True,exist_ok=True)
  shutil.copyfile(best['ref']['par'],root/'best_joint_MLE.par');shutil.copyfile(best['ref']['pv'],root/'best_joint_MLE.pv');write(root/'best_joint_MLE.json',point)
  np.savez_compressed(root/'expected.npz',probability=best['pred'])
  bound=[]
  for k,v in point.items():
   if k.startswith('N') and (v<=220 or v>=1.8e7):bound.append(k)
   if k=='TSPLIT' and (v<=1100 or v>=4.5e6):bound.append(k)
   if k.startswith('M') and (v<=1.1e-8 or v>=9e-4):bound.append(k)
  summary=dict(config=config,model=config_name(config)[0],Ne_epochs=config_name(config)[1],k=modelinfo[config]['n_parameters'],log10_likelihood=best['mean'],MC_SD_log10=best['sd'],MC_SE_log10=best['se'],AIC=2*modelinfo[config]['n_parameters']-2*math.log(10)*best['mean'],heldout_log10_likelihood=best['held'],near_optimum_independent_starts=len(near),stable_likelihood_recovery=stable,split_generations=point['TSPLIT'],boundary_parameters=','.join(bound))
  adequacy=[]
  for k in ['pi_A','pi_D','dxy','hudson_Fst']:
   lower,upper=inputdata['observed_block_bootstrap_95']['heldout'][k];expected=best['metrics'][k]
   adequacy.append(dict(config=config,metric=k,predicted=expected,fit_observed=inputdata['metrics']['fit'][k],heldout_observed=inputdata['metrics']['heldout'][k],heldout_block_bootstrap_lower=lower,heldout_block_bootstrap_upper=upper,inside_heldout_interval=lower<=expected<=upper))
  summary['adequate_all_four_scalars']=all(x['inside_heldout_interval'] for x in adequacy)
  tsv(root/'adequacy.tsv',adequacy)
  tsv(root/'rescored_finalists.tsv',[dict(rank=i+1,log10_likelihood=r['mean'],MC_SD=r['sd'],MC_SE=r['se'],source_key=r['ref']['case']['key'],**{k:v for k,v in r['ref']['parameters'].items() if k not in ['MaxEstLhood','MaxObsLhood']}) for i,r in enumerate(candidates)])
  choices[config]=dict(summary=summary,candidate_pvs=[r['ref']['pv'] for r in candidates[:5]],best_pv=str(root/'best_joint_MLE.pv'));summaries.append(summary);allrows+=adequacy
 minimum=min(r['AIC'] for r in summaries)
 for r in summaries:r['delta_AIC']=r['AIC']-minimum
 tsv(ROOT/'results/model_comparison.tsv',summaries);tsv(ROOT/'results/adequacy.tsv',allrows)
 tsv(ROOT/'results/point_parameters.tsv',[dict(config=c,parameter=k,value=v,diploid_Ne=v/2 if k.startswith('N') else '') for c in CONFIGS for k,v in read(ROOT/'results/models'/c/'best_joint_MLE.json').items()])
 # Predictive residuals include absolute invariant mass, not just normalized polymorphic shape.
 residual=[]
 for config in CONFIGS:
  p=np.load(ROOT/'results/models'/config/'expected.npz')['probability']
  for role in ['fit','heldout']:
   observed=readfs(ROOT/f'inputs/{role}_MSFS.obs');expected=p*observed.sum()
   for i,j in np.ndindex((21,21)):
    residual.append(dict(config=config,role=role,anc_count=i,der_count=j,observed=observed[i,j],expected=expected[i,j],pearson_residual=(observed[i,j]-expected[i,j])/math.sqrt(max(1,expected[i,j]))))
 tsv(ROOT/'results/SFS_residuals.tsv',residual)
 winner=min(summaries,key=lambda r:r['AIC']);write(ROOT/'results/original_fit_completion.json',dict(models=choices,working_AIC_winner=winner['config'],interpretation='Composite likelihood AIC is a working ranking, not calibrated model posterior probability. Scalar adequacy is separate from ranking; no LD validation claimed.'))
 return read(ROOT/'results/original_fit_completion.json')

def bootstrap_cases(fit):
 winner=fit['working_AIC_winner'];info=fit['models'][winner]
 if not info['summary']['stable_likelihood_recovery']:
  write(ROOT/'results/bootstrap_not_started.json',dict(reason='Leading likelihood not repeatedly recovered by at least three independent starts; preserve point fits as provisional.',config=winner));return []
 data=np.load(ROOT/'inputs/block_sfs.npz');arr=data['spectra'][data['roles']=='fit'];out=ROOT/'inputs/bootstrap';out.mkdir(exist_ok=True)
 draws=[];cases=[]
 for b in range(1,101):
  rng=np.random.default_rng(seed(f'bootstrap-draw-{b}'));idx=rng.integers(len(arr),size=len(arr));fs=arr[idx].sum(0)
  obs(out/f'{b:04d}_MSFS.obs',fs);draws.append(dict(bootstrap=b,block_ids=data['ids'][data['roles']=='fit'][idx].tolist(),callable_sites=round(fs.sum())))
  for start in range(1,11):
   kw=dict(bootstrap=b,n=100000,loops=60)
   if start<=5:kw['init']=info['candidate_pvs'][start-1]
   cases.append(case(winner,'bootstrap',100*b+start,**kw))
 write(ROOT/'design/bootstrap_draws.json',draws)
 return cases

def finish():
 fit=read(ROOT/'results/original_fit_completion.json');cases=read(ROOT/'design/cases.json');winner=fit['working_AIC_winner'];rows=[];diagnostics=[]
 for b in range(1,101):
  refs=[r for r in completed(cases,'bootrefine') if r['case']['bootstrap']==b]
  if not refs:continue
  best=max(refs,key=lambda r:r['parameters']['MaxEstLhood']);p=best['parameters']
  rows.append(dict(bootstrap=b,config=winner,**p))
  initial=[r for r in completed(cases,'bootstrap') if r['case']['bootstrap']==b]
  splits=[r['parameters']['TSPLIT'] for r in initial]
  scores=sorted([r['parameters']['MaxEstLhood'] for r in refs],reverse=True)
  diagnostics.append(dict(bootstrap=b,finite_initial_starts=len(initial),refined_starts=len(refs),best_minus_second_refined_log10_likelihood=scores[0]-scores[1] if len(scores)>1 else '',initial_max_min_split_ratio=max(splits)/min(splits),refined_split_ratio=max(r['parameters']['TSPLIT'] for r in refs)/min(r['parameters']['TSPLIT'] for r in refs),boundary_size_parameters=','.join(k for k,v in p.items() if k.startswith('N') and (v<=220 or v>=1.8e7))))
 if rows:
  tsv(ROOT/'results/bootstrap_joint_estimates.tsv',rows)
  tsv(ROOT/'results/bootstrap_optimizer_diagnostics.tsv',diagnostics)
  intervals=[]
  for k in rows[0]:
   if k in ['bootstrap','config','MaxEstLhood','MaxObsLhood']:continue
   lower,median,upper=np.quantile([r[k] for r in rows],[.025,.5,.975])
   record=dict(parameter=k,point_estimate=read(ROOT/'results/models'/winner/'best_joint_MLE.json').get(k,''),lower=lower,median=median,upper=upper,n_bootstrap=len(rows),units='haploid gene copies' if k.startswith('N') else 'generations' if k.startswith('T') else 'migration probability per generation')
   if k.startswith('N'):record.update(diploid_Ne_lower=lower/2,diploid_Ne_median=median/2,diploid_Ne_upper=upper/2)
   intervals.append(record)
  tsv(ROOT/'results/bootstrap_conditional_intervals.tsv',intervals)
 write(ROOT/'results/completion.json',dict(completed=time.time(),original_fit=True,bootstrap_replicates=len(rows),conditional_working_model=winner,not_posterior=True,adequacy=fit['models'][winner]['summary']['adequate_all_four_scalars']))
 report()

def report():
 f=ROOT/'results/model_comparison.tsv'
 if not f.exists():return
 rows=list(csv.DictReader(f.open(),delimiter='\t'))
 text='# Corrected North fastsimcoal2 results\n\n'
 text+='Fresh callable-fourfold SFS; sample 0 ancestral and sample 1 derived, projected to20 chromosomes each. Rates mu=1.5e-8/site/generation and generation=1year. All Ne values are converted from FSC haploid gene copies by dividing by2; times remain generations.\n\n'
 text+='|Model|Ne epochs|Split (generations)|Delta composite AIC|Repeated optimum recovery|All four heldout scalars covered|\n|---|---:|---:|---:|---|---|\n'
 for r in rows:text+=f'|{r["model"]}|{r["Ne_epochs"]}|{float(r["split_generations"]):,.0f}|{float(r["delta_AIC"]):,.1f}|{r["stable_likelihood_recovery"]}|{r["adequate_all_four_scalars"]}|\n'
 text+='\nComposite AIC rankings are exploratory under linked sites, not calibrated model probabilities. Conditional physical-block bootstrap intervals, when released, condition on the working model, mutation rate and generation time. Fourfold sites are a neutral proxy; no LD adequacy is inferred from an SFS fit. Boundary parameters, independent-start recovery, Monte Carlo variation, original joint parameter vectors and holdout residuals are preserved in the associated TSVs. Old FSC and SLiM demographies are unchanged.\n'
 (ROOT/'results/RESULTS.md').write_text(text)
 env=BASE/'selection_scans/clues2_north_fst_trajectories_20261107/software/R_environment.sh'
 plotting=ROOT/'software/plot_results.R'
 if plotting.exists():
  with open(ROOT/'logs/plot.log','w') as log:
   p=subprocess.run(['bash','-c',f'source {shlex.quote(str(env))}\nRscript {shlex.quote(str(plotting))} {shlex.quote(str(ROOT))}'],stdout=log,stderr=subprocess.STDOUT)
  if p.returncode:write(ROOT/'results/plot_error.json',dict(returncode=p.returncode))
  else:
   skill=Path('/path/to/figure_qa_helpers')
   figure=ROOT/'results/figures/north_FSC_model_fit.pdf';qa=[]
   envvars=os.environ.copy();envvars['PYTHONPATH']=str(ROOT/'software/figure_qa_deps')
   for tool,args in [
    ('validate_figure.py',[str(plotting),'--json']),
    ('audit_pdf_text.py',[str(figure),'--min-pt','5','--json']),
    ('audit_figure_collisions.py',[str(figure),'--json-out',str(figure.with_suffix('.collision-audit.json')),'--overlay-pdf',str(figure.with_suffix('.collision-audit.pdf'))])]:
    logpath=ROOT/'logs'/f'{tool}.log'
    with open(logpath,'w') as log:
     proc=subprocess.run([str(PY),str(skill/'scripts'/tool)]+args,stdout=log,stderr=subprocess.STDOUT,env=envvars)
    qa.append(dict(tool=tool,returncode=proc.returncode,log=str(logpath)))
   write(ROOT/'results/figure_qa_status.json',dict(checks=qa,automated_checks_pass=all(x['returncode']==0 for x in qa),human_visual_review_still_required=True))
 # Add a result pointer once; full methods stay in the established documents.
 marker='<!-- corrected-north-fsc-20261107-results -->'
 for name in ['03_demographic_history_and_colonization.md','22_pairwise_fsc_gene_flow_workflow.md','20_current_chapter_results_summary.md']:
  p=BASE/name;s=p.read_text()
  if marker not in s:p.write_text(marker+'\n\nCorrected North FSC results are available in [the independent result report](fsc_north_corrected_fourfold_20261107/results/RESULTS.md), with model comparison, absolute SFS residuals, heldout scalar checks and conditional block-bootstrap status. Interpret rankings together with optimization and adequacy flags.\n\n'+s)

def advance():
 if not (ROOT/'inputs/completion.json').exists():return
 cases=read(ROOT/'design/cases.json') if (ROOT/'design/cases.json').exists() else []
 if not cases:
  ensure_new([case(c,'start',1,n=100000,loops=60) for c in CONFIGS]);return
 # Short native fixtures validate parsing; actual first optimization starts are retained.
 first=[c for c in cases if c['stage']=='start' and c['replicate']==1]
 fixtures=(ROOT/'design/template_io_checks/completion.json').exists()
 if not fixtures and not all(status_path(c).exists() for c in first):return
 if len([c for c in cases if c['stage']=='start'])<800:
  ensure_new([case(c,'start',i,n=100000,loops=60) for c in CONFIGS for i in range(2,101)]);return
 summarize_initial()
 next_cases=[]
 for config in CONFIGS:
  starts=[c for c in cases if c['stage']=='start' and c['config']==config]
  if all(status_path(c).exists() for c in starts) and not any(c['stage']=='refine' and c['config']==config for c in cases):
   ranked=sorted(completed(cases,'start',config),key=lambda r:r['parameters']['MaxEstLhood'],reverse=True)[:10]
   next_cases += [case(config,'refine',i+1,n=1000000,loops=100,init=r['pv'],parent_key=r['case']['key']) for i,r in enumerate(ranked)]
  refs=[c for c in cases if c['stage']=='refine' and c['config']==config]
  if len(refs)==10 and all(status_path(c).exists() for c in refs) and not any(c['stage']=='score' and c['config']==config for c in cases):
   next_cases += [case(config,'score',10*rank+rep,n=2000000,par=read(status_path(r))['par'],parent_key=r['key']) for rank,r in enumerate(refs,1) for rep in range(1,4)]
 if next_cases:ensure_new(next_cases);return
 scores=[c for c in cases if c['stage']=='score']
 if len(scores)!=240 or not all(status_path(c).exists() for c in scores):return
 if not (ROOT/'results/original_fit_completion.json').exists():
  fit=evaluate_finalists();report();new=bootstrap_cases(fit)
  if new:ensure_new(new)
  else:finish()
  return
 boots=[c for c in cases if c['stage']=='bootstrap']
 if not boots:return
 next_cases=[]
 for b in range(1,101):
  group=[c for c in boots if c['bootstrap']==b]
  if all(status_path(c).exists() for c in group) and not any(c['stage']=='bootrefine' and c['bootstrap']==b for c in cases):
   ranked=sorted([read(status_path(c)) for c in group],key=lambda r:r['parameters']['MaxEstLhood'],reverse=True)[:2]
   next_cases += [case(group[0]['config'],'bootrefine',b*10+i+1,n=1000000,loops=80,bootstrap=b,init=r['pv']) for i,r in enumerate(ranked)]
 if next_cases:ensure_new(next_cases);return
 br=[c for c in cases if c['stage']=='bootrefine']
 if len(br)==200 and all(status_path(c).exists() for c in br):finish()

def monitor():
 start=time.time();lock=open(ROOT/'design/monitor.lock','w');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 while time.time()-start<20*3600:
  if (ROOT/'design/USER_STOPPED.json').exists():return
  try:
   # Fresh entrypoint on each tick lets authorized controller repairs take effect
   # without stopping healthy workers or repeatedly replacing the monitor.
   subprocess.run([str(PY),'-B',str(SELF),'tick'],check=True)
   if (ROOT/'results/completion.json').exists():return
  except Exception:
   with open(ROOT/'logs/monitor_errors.log','a') as f:f.write(time.ctime()+'\n'+traceback.format_exc()+'\n')
   write(ROOT/'results/controller_error.json',dict(time=time.time(),traceback=traceback.format_exc()))
  time.sleep(45)
 # The successor waits for this process to release the lock; no active workers are changed.
 lock.close();submit_monitor()

def tick():
 if (ROOT/'design/USER_STOPPED.json').exists():return
 if (ROOT/'design/CORE_MIGRATION_IN_PROGRESS.json').exists():return
 recover();advance()
 cases=read(ROOT/'design/cases.json') if (ROOT/'design/cases.json').exists() else []
 counts={}
 for c in cases:
  r=counts.setdefault(c['stage'],dict(planned=0,complete=0));r['planned']+=1;r['complete']+=int(status_path(c).exists())
 write(ROOT/'results/status.json',dict(updated=time.time(),monitor_job=os.environ.get('SLURM_JOB_ID'),stages=counts))

def main():
 for d in ['design','inputs','results','logs','cases']:(ROOT/d).mkdir(exist_ok=True)
 mode=sys.argv[1]
 if mode=='prepare':prepare()
 elif mode=='worker':worker(int(sys.argv[2]))
 elif mode=='monitor':monitor()
 elif mode=='tick':tick()
 elif mode=='advance':advance()
 elif mode=='report':report()
 elif mode=='launch':
  prep=cmd(['sbatch','--parsable','--account=coughlan','--partition=day,ycga','--cpus-per-task=1','--mem=4096M','--time=02:00:00','--job-name=nfsc27_prepare',f'--output={ROOT}/logs/prepare_%j.out','--wrap',f'exec {PY} -B {SELF} prepare']).strip().split(';')[0]
  jid=submit_monitor();write(ROOT/'design/submission.json',dict(prepare=prep,monitor=jid))
 else:raise ValueError(mode)
if __name__=='__main__':main()
