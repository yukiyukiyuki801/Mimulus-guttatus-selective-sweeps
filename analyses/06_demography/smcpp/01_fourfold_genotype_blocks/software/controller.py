from common import *
import sys,time,fcntl,shlex,traceback,math
ACTIVE={'RUNNING','PENDING','CONFIGURING','COMPLETING','REQUEUED','SUSPENDED','RESIZING'}
TERMINAL={'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','PREEMPTED','NODE_FAIL','BOOT_FAIL','DEADLINE'}
def status(case):return R/f'results/cases/{case["key"]}.json'
def add_cases(new):
 cases=read(R/'design/cases.json') if (R/'design/cases.json').exists() else []
 old={c['key'] for c in cases}
 for c in new:
  if c['key'] not in old:cases.append(dict(c,id=len(cases)+1));old.add(c['key'])
 write(R/'design/cases.json',cases);return cases

def allocation(stage):
 return {'extract':dict(mem=8,hours=24,cpus=1),'block':dict(mem=4,hours=4,cpus=1),'assemble':dict(mem=8,hours=12,cpus=1),'fit':dict(mem=2,hours=12,cpus=1),'summary':dict(mem=8,hours=4,cpus=1)}[stage].copy()
def command(cmd):return subprocess.run(cmd,capture_output=True,text=True,check=True).stdout.strip()
def launch(indices,alloc):
 assert indices and not stopped()
 batch=seed(str(time.time_ns())+str(indices));mapping=R/f'design/batches/{batch}.json';write(mapping,indices)
 script=R/f'design/batches/{batch}.sh';script.write_text(f'''#!/bin/bash
set -euo pipefail
module load BCFtools/1.21-GCC-12.2.0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec {PYTHON} {Path(__file__).resolve()} worker {mapping} "$SLURM_ARRAY_TASK_ID" {alloc['mem']}
''')
 # Scheduling limits belong to Slurm, never an arbitrary array % cap.
 cmd=['sbatch','--parsable','--account=prio_coughlan','--qos=prio_coughlan','--partition=priority','--nice=1000',f'--cpus-per-task={alloc["cpus"]}',f'--mem={alloc["mem"]}G',f'--time={alloc["hours"]}:00:00',f'--array=1-{len(indices)}','--job-name=stairway2','--output='+str(R/'logs/worker_%A_%a.out'),'--error='+str(R/'logs/worker_%A_%a.err'),str(script)]
 job=command(cmd).split(';')[0];return [dict(case=i,job=f'{job}_{a}',allocation=alloc,submitted=time.time(),generation=1) for a,i in enumerate(indices,1)]
def recover(state,alloc):
 a=alloc.copy()
 if state=='OUT_OF_MEMORY':a['mem']*=2
 elif state=='TIMEOUT':
  if a['hours']>=168:return None
  a['hours']=min(168,a['hours']*2)
 elif state not in {'PREEMPTED','NODE_FAIL','BOOT_FAIL'}:return None
 if a['mem']>256 or a['hours']>168:return None
 return a

def advance():
 if stopped():return
 cases=read(R/'design/cases.json');by={c['id']:c for c in cases};jobs=read(R/'design/jobs.json') if (R/'design/jobs.json').exists() else []
 live={}
 q=subprocess.run(['squeue','-u','ps2327','-h','-r','-o','%i|%T'],text=True,capture_output=True,check=True)
 for line in q.stdout.splitlines():
  z=line.split('|');live[z[0]]=z[1]
 pending=[];recoveries=[];held=[]
 # Only query scheduler accounting for this pipeline's unfinished vanished jobs.
 latest={j['case']:j for j in jobs}
 missing=[j['job'] for i,j in latest.items() if not status(by[i]).exists() and j['job'] not in live]
 acct={}
 for a in range(0,len(missing),300):
  p=subprocess.run(['sacct','-n','-P','-j',','.join(missing[a:a+300]),'--format=JobID%80,State,ExitCode,MaxRSS,Elapsed'],capture_output=True,text=True,check=True)
  for line in p.stdout.splitlines():
   z=line.split('|')
   if z[0] in missing:acct[z[0]]=z
 for c in cases:
  if status(c).exists():continue
  j=latest.get(c['id'])
  if j is None:pending.append((c['id'],allocation(c['stage']),1));continue
  if j['job'] in live:continue
  aa=acct.get(j['job'])
  if not aa:continue
  state=aa[1].split()[0].split('+')[0]
  if state not in TERMINAL:continue
  failure=R/f'results/failures/{c["key"]}.json';fj=read(failure) if failure.exists() else {}
  # Java heap exhaustion can precede Slurm OOM; distinguish it from a generic exception.
  if state in ['FAILED','COMPLETED']:
   stderr=R/f'logs/worker_{j["job"].replace("_","_")}.err'
   native=R/f'logs/{c["key"]}.native.log'
   txt=''.join(p.read_text(errors='replace')[-3000:] for p in [stderr,native] if p.exists())
   if 'OutOfMemoryError' in txt or 'oom-kill' in txt or 'oom_kill' in txt:state='OUT_OF_MEMORY'
  new=recover(state,j['allocation'])
  if new is not None and j['generation']<12:
   pending.append((c['id'],new,j['generation']+1));recoveries.append(dict(case=c['key'],old_job=j['job'],reason=state,accounting=aa,old_allocation=j['allocation'],new_allocation=new,preserve_case_seed=True))
  else:held.append(dict(case=c['key'],job=j['job'],state=state,failure=fj))
 grouped={}
 for i,a,g in pending:grouped.setdefault(tuple(sorted(a.items())),[]).append((i,g))
 for ak,vals in grouped.items():
  for start in range(0,len(vals),800):
   portion=vals[start:start+800];new=launch([i for i,g in portion],dict(ak))
   for j,(_,g) in zip(new,portion):j['generation']=g
   jobs+=new;write(R/'design/jobs.json',jobs)
 if recoveries:
  path=R/'results/resource_recovery.json';write(path,(read(path) if path.exists() else [])+recoveries)
 stages={}
 for c in cases:
  z=stages.setdefault(c['stage'],dict(planned=0,complete=0));z['planned']+=1;z['complete']+=status(c).exists()
 def done(stage):return stage in stages and stages[stage]['complete']==stages[stage]['planned']
 if done('extract') and 'block' not in stages:
  tasks=[]
  for c in read(R/'design/chromosomes.json'):
   tasks += [dict(chrom=c['chrom'],block=i) for i in range(math.ceil(c['length']/1000000))]
  write(R/'design/block_tasks.json',tasks);add_cases([dict(stage='block',key=f'block_{t["chrom"]}_{t["block"]:03d}',task=t) for t in tasks])
 if done('block') and 'assemble' not in stages:add_cases([dict(stage='assemble',key='assemble')])
 if done('assemble') and 'fit' not in stages:
  import native
  new=[]
  for f in read(R/'design/fitsets.json'):new+=list(native.blueprint(f))
  add_cases(new)
 if 'fit' in stages:
  names={c['fitset'] for c in cases if c['stage']=='fit'};existing={c.get('fitset') for c in cases if c['stage']=='summary'}
  new=[]
  for name in names-existing:
   cs=[c for c in cases if c['stage']=='fit' and c['fitset']==name]
   if all(status(c).exists() for c in cs):new.append(dict(stage='summary',fitset=name,key='summary_'+name))
  if new:add_cases(new)
 if done('fit') and done('summary'):
  names={c['fitset'] for c in cases if c['stage']=='fit'};summ={c['fitset'] for c in cases if c['stage']=='summary'}
  if names==summ:
   write(R/'results/completion.json',dict(state='native_inference_complete',fitsets=len(names),stages=stages,pooled_structure_warning=True,custom_comparison_figures_pending=True))
 write(R/'results/status.json',dict(time=time.time(),monitor=os.environ.get('SLURM_JOB_ID'),state='held_errors' if held else 'running',stages=stages,held=held,running_or_queued=sum(j['job'] in live for j in latest.values())))

def submit_monitor():
 p=R/'design/monitor.sh';p.write_text(f'''#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
exec {PYTHON} {Path(__file__).resolve()} monitor
''')
 job=command(['sbatch','--parsable','--account=prio_coughlan','--qos=prio_coughlan','--partition=priority','--cpus-per-task=1','--mem=2G','--time=23:00:00','--job-name=stairway_monitor','--output='+str(R/'logs/monitor_%j.out'),'--error='+str(R/'logs/monitor_%j.err'),str(p)]).split(';')[0]
 write(R/'design/monitor_submission.json',dict(job=job,time=time.time()));return job

def worker(mapping,index,mem):
 verify();assert not stopped();case=read(R/'design/cases.json')[read(mapping)[index-1]-1]
 if status(case).exists():return
 try:
  import data,native
  if case['stage']=='extract':data.extract(case['task']);result=dict(state='complete')
  elif case['stage']=='block':data.observed_block(case['task']);result=dict(state='complete')
  elif case['stage']=='assemble':data.assemble();result=read(R/'inputs/completion.json')
  elif case['stage']=='fit':result=native.fit(case,mem)
  elif case['stage']=='summary':result=native.summarize(case)
  else:raise ValueError(case)
  write(status(case),dict(result,case=case['key'],job=os.environ.get('SLURM_JOB_ID'),time=time.time()))
 except Exception:
  write(R/f'results/failures/{case["key"]}.json',dict(time=time.time(),traceback=traceback.format_exc()));raise

if __name__=='__main__':
 mode=sys.argv[1]
 if mode=='worker':worker(Path(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]))
 elif mode=='launch':
  verify();print(submit_monitor())
 elif mode=='monitor':
  begin=time.time()
  with (R/'design/monitor.lock').open('w') as lock:
   try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
   except BlockingIOError:sys.exit(0)
   while not stopped():
    verify()
    try:advance()
    except Exception:
     write(R/'results/monitor_error.json',dict(time=time.time(),traceback=traceback.format_exc()))
    if (R/'results/completion.json').exists():break
    if time.time()-begin>20*3600:submit_monitor();break
    time.sleep(45)
 elif mode=='advance':verify();advance()
 else:raise ValueError(mode)
