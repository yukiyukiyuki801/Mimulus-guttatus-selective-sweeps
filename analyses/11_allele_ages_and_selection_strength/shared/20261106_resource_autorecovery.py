#!/usr/bin/env python3
"""Persistent, scheduling-only recovery for the currently authorized analyses.

The simulator command, array index, seeds and biological contracts are retained.
Only memory, execution budgets, eligible queues and callback dependencies change.
diPloSHIC keeps its existing independent resource monitor.
"""
from pathlib import Path
import collections,fcntl,hashlib,json,math,os,re,shlex,subprocess,sys,time,traceback

B=Path(__file__).resolve().parents[1]
R=B/'selection_scans/resource_recovery_20261106'
SCRIPT=Path(__file__).resolve()
PY=B/'tools/slim_origin_env/bin/python'
ROOTS={
 'sp100':B/'selection_scans/slim_singlepop_q100_parameter_recovery_20261106',
 'q10':B/'selection_scans/slim_north_q10_fixation_efficiency_20261106',
 'demography':B/'selection_scans/slim_north_demography_four_models_q100_20261106',
 'beast':B/'phylogeny_dating/recent_guttatus_coalescent_20261023/restored_taxa_fixed_topology_20261030',
}
PREFIX={'sp100':'slim_sp100_','q10':'slim_q10_','demography':'ndem100_','beast':'mim_restore_dating_round'}
ACTIVE={'RUNNING','PENDING','COMPLETING','CONFIGURING','SUSPENDED','REQUEUED','RESIZING'}

def read(p):return json.loads(Path(p).read_text())
def write(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+f'.{os.getpid()}.tmp')
 t.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n');t.replace(p)
def append(p,x):
 p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('a') as f:f.write(json.dumps(x,allow_nan=False)+'\n')
def lines(p):
 if not p.exists():return []
 result=[]
 for line in p.read_text().splitlines():
  try:result.append(json.loads(line))
  except json.JSONDecodeError:pass
 return result
def command(args):return subprocess.check_output(args,text=True,stderr=subprocess.PIPE)
def stopped(root):
 return any((root/x).exists() for x in ['design/USER_STOPPED.json','design/user_stop.json','results/user_stopped.json','design/user_stop_for_q100.json'])
def identity(name):
 for workflow,prefix in PREFIX.items():
  if name.startswith(prefix):
   mode='chain' if workflow=='beast' else name[len(prefix):]
   allowed={'worker','prefix','feature','fit'} if workflow in ['q10','sp100'] else {'extract','ld','benchmark','fixtures'} if workflow=='demography' else {'chain'}
   if mode in allowed:return workflow,mode
 return None

def known_jobs():
 jobs=set()
 for wf,root in ROOTS.items():
  for row in lines(root/'design/jobs.jsonl'):
   value=str(row.get('job',''))
   for token in value.split(':'):
    if token.isdigit():jobs.add(token)
  if wf=='demography':
   for name in ['submission.json','runtime_submission.json','recovery.json']:
    f=root/'design'/name
    if f.exists():
     rows=read(f)
     for row in rows if isinstance(rows,list) else [rows]:
      if str(row.get('job','')).isdigit():jobs.add(str(row['job']))
 for row in lines(R/'jobs.jsonl'):jobs.add(str(row['job']))
 return sorted(jobs,key=int)

def accounting():
 ids=known_jobs()
 if not ids:return []
 fields=['JobID','JobName%160','State','ExitCode','ReqMem','Timelimit','ElapsedRaw','Submit','ReqCPUS']
 text=command(['sacct','-j',','.join(ids),'-X','-n','-P','--format='+','.join(fields)])
 result=[]
 for line in text.splitlines():
  x=line.split('|')
  if len(x)<9 or not re.fullmatch(r'\d+(?:_\d+)?',x[0]):continue
  info=identity(x[1])
  if not info:continue
  jid=x[0];master,index=(jid.split('_',1)+[None])[:2] if '_' in jid else (jid,None)
  result.append(dict(job=jid,master=master,index=int(index) if index is not None else None,
   workflow=info[0],mode=info[1],name=x[1],state=x[2].split()[0].rstrip('+'),exit=x[3],memory=x[4],
   limit=x[5],elapsed=int(x[6] or 0),submitted=x[7],cpus=int(x[8] or 1)))
 return result

def queue():
 result=[]
 for line in command(['squeue','-u','ps2327','-h','-r','-o','%i|%j|%T']).splitlines():
  j,n,s=line.split('|');result.append(dict(job=j,name=n,state=s))
 return result

def complete(row):
 root=ROOTS[row['workflow']];wf=row['workflow'];mode=row['mode'];i=row['index']
 if wf=='beast':return row['state']=='COMPLETED'
 if wf=='sp100':
  if mode=='worker':
   cases=[x for x in read(root/'design/cases.json') if x['family']==i]
   return bool(cases) and all((root/f'runs/task_{x["task_id"]:05d}/completion.json').exists() for x in cases)
  if mode=='feature':return (root/f'features/task_{i:05d}/completion.json').exists()
  return (root/f'results/{"anc" if i==1 else "der"}/completion.json').exists()
 if wf=='q10':
  if mode=='prefix':return (root/f'q10/shared_neutral/north/family_{i:05d}/complete.json').exists()
  if mode=='worker':
   f=root/f'q10/north/selection/runs/task_{i:05d}/status.json'
   return f.exists() and read(f).get('state')=='complete'
  if mode=='feature':return (root/f'q10/features/task_{i:05d}/completion.json').exists()
  q='q100' if i<=2 else 'q10';t='anc' if i%2 else 'der'
  return all((root/f'fits/{q}_{t}_{p}/results/{t}/completion.json').exists() for p in ['primary','selected'])
 if mode=='extract':return (root/f'results/extract_{i:02d}.json').exists()
 if mode=='fixtures':return (root/'results/fixtures.json').exists()
 if mode=='ld':return (root/f'inputs/blocks/block_{i:04d}/LD_complete.json').exists()
 return (root/f'runs/runtime_{i:02d}/completion.json').exists()

def seconds(value):
 if value in ['UNLIMITED','Partition_Limit','infinite']:return 0
 days=0
 if '-' in value:ds,value=value.split('-');days=int(ds)
 parts=list(map(int,value.split(':')))
 if len(parts)==3:h,m,s=parts
 elif len(parts)==2:h=0;m,s=parts
 else:h=0;m=parts[0];s=0
 return days*86400+h*3600+m*60+s

def memory_gb(value,cpus=1):
 m=re.fullmatch(r'([\d.]+)([KMGT]?)([cn]?)',value)
 if not m:raise ValueError(('Unrecognized memory request',value))
 v=float(m[1])*{'K':1/1048576,'M':1/1024,'G':1,'T':1024,'':1/1024}[m[2]]
 return max(1,math.ceil(v*(cpus if m[3]=='c' else 1)))

def submit_line(row):
 raw=command(['sacct','-j',row['job'],'-X','-n','-P','--format=SubmitLine%12000']).strip().splitlines()
 if not raw:raise RuntimeError('No source submit line: '+row['job'])
 argv=shlex.split(raw[-1].rstrip('|'));script=Path(argv[-1]);assert script.is_file(),script
 return argv,script,script.read_text()

def option(argv,name):
 for i,x in enumerate(argv):
  if x.startswith(name+'='):return x.split('=',1)[1]
  if x==name and i+1<len(argv):return argv[i+1]
 return None

def log_tail(row,argv):
 value=option(argv,'--error')
 if not value:return ''
 value=value.replace('%x',row['name']).replace('%A',row['master']).replace('%a',str(row['index'] if row['index'] is not None else 4294967294)).replace('%j',row['job'])
 p=Path(value)
 if not p.exists():return ''
 with p.open('rb') as f:f.seek(max(0,p.stat().st_size-64000));return f.read().decode(errors='replace')

def classify(state,error,elapsed,budget):
 # Explicit wrapper timeout precedes its own SIGKILL/-9 consequence.
 if state=='TIMEOUT' or re.search(r'TimeoutExpired|time_budget|DUE TO TIME LIMIT|timed out after',error,re.I):return 'time'
 if state=='OUT_OF_MEMORY' or re.search(r'oom_kill|out.of.memory|OutOfMemoryError|Java heap space',error,re.I):return 'memory'
 if state in ['PREEMPTED','NODE_FAIL','BOOT_FAIL']:return 'preemption_or_node'
 if re.search(r'CalledProcessError\(-9|returncode[=: ]+-9|SIGKILL',error):return 'memory'
 if state=='COMPLETED' and budget and elapsed>=.95*budget:return 'time'
 return None

def partition(mem,hours,beast=False):
 if hours<=24 and mem<=479:return 'day,ycga' if beast else 'day,ycga,scavenge'
 if hours<=72 and mem<=479:return 'ycga,week'
 if hours<=168 and mem<=512:return 'week,ycga_long' if mem<=479 else 'week'
 if hours<=336 and mem<=479:return 'ycga_long'
 if hours<=672 and mem<=180:return 'long'
 raise RuntimeError(f'No configured compatible allocation for {mem}GB/{hours}h; preserve case and report')

def rewrite(script,mem,hours,part,budget,beast=False):
 replacements={'mem':str(mem)+'G','time':f'{hours}:00:00','partition':part}
 for key,val in replacements.items():
  pat=r'^#SBATCH --'+key+r'(?:=|\s+).*$'
  if re.search(pat,script,re.M):script=re.sub(pat,'#SBATCH --'+key+'='+val,script,flags=re.M)
  else:script=script.replace('#!/bin/bash','#!/bin/bash\n#SBATCH --'+key+'='+val,1)
 for name in ['SLIM_BRANCH_SECONDS','NDEM_SECONDS']:
  script=re.sub(r'\b'+name+r'=\d+',name+'='+str(budget),script)
 if beast:
  # Env is read by the scheduling-only Java launcher adaptation.
  script=script.replace('set -euo pipefail',f'set -euo pipefail\nexport CH4_BEAST_HEAP_GB={max(1,int(mem*.75))} CH4_BEAST_SECONDS={budget}',1)
 return script

def callback_names(wf,mode,name):
 if wf=='beast':return [name.replace('dating_round','dating_collect')]
 prefix=PREFIX[wf]
 return [prefix+('report' if mode=='fit' else 'advance')] if wf in ['sp100','q10'] else [prefix+('advance' if mode in ['extract','fixtures'] else 'collect')]

def bind_callbacks(row,newjob,q):
 changed=[]
 for item in q:
  if item['state']!='PENDING' or item['name'] not in callback_names(row['workflow'],row['mode'],row['name']):continue
  detail=command(['scontrol','show','job',item['job']]);m=re.search(r'\bDependency=(\S+)',detail)
  old=m.group(1) if m else '';parents=re.findall(r'(?:afterany|afterok|afternotok|aftercorr|after):([0-9]+)',old)
  parents=list(dict.fromkeys(parents+([newjob] if newjob else [])))
  if parents:subprocess.run(['scontrol','update','JobId='+item['job'],'Dependency=afterany:'+':'.join(parents)],check=True,capture_output=True,text=True)
  changed.append(item['job'])
 if not changed and not any(x['name'] in callback_names(row['workflow'],row['mode'],row['name']) and x['state']=='RUNNING' for x in q):
  root=ROOTS[row['workflow']];wf=row['workflow'];name=callback_names(wf,row['mode'],row['name'])[0]
  if wf=='beast':candidates=[root/'software'/(name.removeprefix('mim_restore_')+'.sbatch')]
  else:
   stem=name.removeprefix(PREFIX[wf]);candidates=sorted((root/'software/jobs').glob(stem+'_*.sbatch'),key=lambda p:p.stat().st_mtime,reverse=True)
  if candidates and candidates[0].is_file():
   source=candidates[0];dest=R/f'jobs/callback_{time.time_ns()}.sbatch';dest.write_text(source.read_text())
   parents=([newjob] if newjob else [])+[x['job'].split('_')[0] for x in q if identity(x['name']) and identity(x['name'])[0]==wf]
   args=['sbatch','--parsable',
    '--output='+str(root/'logs/%x_%A_%a.out'),'--error='+str(root/'logs/%x_%A_%a.err'),str(dest)]
   if parents:args.insert(2,'--dependency=afterany:'+':'.join(dict.fromkeys(parents)))
   callback=command(args).strip().split(';')[0];changed.append(callback)
   append(R/'jobs.jsonl',dict(job=callback,workflow=wf,mode='coordinator',source_script=str(source),after=parents,time=time.time()))
 return changed

def handoff_continuations(latest,q):
 """Restore a controller after resource recovery, including its old retry cap.

 A non-resource error is held for an actual repair instead of a fast retry loop.
 """
 restored=[]
 for wf,root in ROOTS.items():
  path=root/'results/resource_recovery_wait.json'
  if not path.exists() or stopped(root):continue
  wait=read(path)
  if not wait.get('enabled',True):continue
  items=wait.get('requests',[wait]);example=None;unresolved=False;unknown=False
  for item in items:
   for i in item['ids']:
    row=latest.get((wf,item['mode'],i))
    if row is None:unknown=True;continue
    example=row
    if complete(row):continue
    unresolved=True
    if row['state'] in ACTIVE or any(x['job']==row['job'] for x in q):continue
    unknown=True
  if example is None or unknown:continue
  names=callback_names(wf,example['mode'],example['name'])
  if any(x['name'] in names for x in q):continue
  callback=bind_callbacks(example,None,q)
  if callback:
   restored+=callback;wait.update(enabled=False,resumed_at=time.time(),callback=callback,unresolved_jobs_still_running=unresolved);write(path,wait);q=queue()
 return restored

def retry(row,reason,argv,source,script,q):
 mem=memory_gb(row['memory'],row['cpus']);wall=seconds(row['limit']);old_budget=re.search(r'\b(?:SLIM_BRANCH_SECONDS|NDEM_SECONDS)=(\d+)',script)
 old_budget=int(old_budget[1]) if old_budget else min(82000,max(60,wall-600)) if row['workflow']=='beast' else max(60,wall-600)
 newmem=mem*2 if reason=='memory' else mem
 newbudget=old_budget*2 if reason=='time' else old_budget
 if reason=='time' and row['state']=='TIMEOUT':newwall=max(wall*2,newbudget+600)
 elif reason=='time':newwall=max(wall,newbudget+600)
 else:newwall=wall
 hours=max(1,math.ceil(newwall/3600));part=partition(newmem,hours,row['workflow']=='beast')
 token=row['job']+'_'+str(time.time_ns());dest=R/f'jobs/retry_{token}.sbatch';dest.parent.mkdir(exist_ok=True,parents=True)
 dest.write_text(rewrite(script,newmem,hours,part,newbudget,row['workflow']=='beast'))
 subprocess.run(['bash','-n',str(dest)],check=True,capture_output=True)
 cmd=['sbatch','--parsable','--open-mode=append','--requeue',
  '--output='+str(ROOTS[row['workflow']]/'logs/%x_%A_%a.out'),
  '--error='+str(ROOTS[row['workflow']]/'logs/%x_%A_%a.err')]
 if row['index'] is not None:cmd+=['--array='+str(row['index'])]
 job=command(cmd+[str(dest)]).strip().split(';')[0]
 record=dict(job=job,index=row['index'],workflow=row['workflow'],mode=row['mode'],source_job=row['job'],
  reason=reason,previous_memory_GB=mem,memory_GB=newmem,previous_seconds=old_budget,seconds=newbudget,
  wall_hours=hours,partition=part,source_script=str(source),source_script_sha256=hashlib.sha256(script.encode()).hexdigest(),
  retry_script=str(dest),same_case_and_seed=True,time=time.time())
 # Register before callback manipulation: a transient scontrol failure must not
 # lead to submitting the same failed case twice on the next scan.
 append(R/'jobs.jsonl',record)
 changed=bind_callbacks(row,job,q);record['callbacks_updated']=changed
 waitpath=ROOTS[row['workflow']]/'results/resource_recovery_wait.json'
 if changed and waitpath.exists():
  wait=read(waitpath);wait.update(enabled=False,callback=changed,resumed_at=time.time());write(waitpath,wait)
 append(R/'events.jsonl',record)
 if not changed:append(R/'attention.jsonl',dict(time=time.time(),job=job,workflow=row['workflow'],reason='No pending continuation callback; inspect before launching a duplicate coordinator'))
 return record

def scan():
 policy=read(R/'policy.json');q=queue();activejobs={x['job'] for x in q};latest={};attention=[];actions=[]
 for row in accounting():
  key=(row['workflow'],row['mode'],row['index'])
  rank=(row['submitted'],int(row['master']))
  if key not in latest or rank>(latest[key]['submitted'],int(latest[key]['master'])):latest[key]=row
 for row in latest.values():
  wf=row['workflow']
  if not policy['workflows'].get(wf,False) or stopped(ROOTS[wf]):continue
  if row['job'] in activejobs or row['state'] in ACTIVE or row['state'].startswith('CANCELLED') or complete(row):continue
  # Let an already executing continuation controller own its transition.
  names=callback_names(wf,row['mode'],row['name'])
  if any(x['name'] in names and x['state']=='RUNNING' for x in q):continue
  try:
   argv,source,script=submit_line(row);error=log_tail(row,argv)
   budget=re.search(r'\b(?:SLIM_BRANCH_SECONDS|NDEM_SECONDS)=(\d+)',script)
   budget=int(budget[1]) if budget else max(60,seconds(row['limit'])-600)
   reason=classify(row['state'],error,row['elapsed'],budget)
   if reason:
    # Re-read the queue immediately before a mutation to catch controller retries.
    now=queue()
    if any(x['name']==row['name'] and x['job'].split('_')[-1]==str(row['index']) for x in now):continue
    actions.append(retry(row,reason,argv,source,script,now));q=queue()
   else:attention.append(dict(job=row['job'],workflow=wf,mode=row['mode'],state=row['state'],reason='Non-resource error; do not blindly increase allocation',stderr_tail=error[-1000:]))
  except Exception as e:attention.append(dict(job=row['job'],workflow=wf,error=repr(e)))
 restored=handoff_continuations(latest,queue())
 state=dict(heartbeat=time.time(),latest_cases=len(latest),actions_this_scan=actions,callbacks_restored=restored,attention=attention,
  active_monitor_job=os.environ.get('SLURM_JOB_ID'),no_artificial_concurrency_cap=True,
  inference_parameters_changed=False,existing_diploshic_monitor_separate=True)
 write(R/'status.json',state);return state

def launch(dep=None):
 R.mkdir(parents=True,exist_ok=True);(R/'logs').mkdir(exist_ok=True);(R/'jobs').mkdir(exist_ok=True)
 path=R/'monitor.sbatch';path.write_text(f'''#!/bin/bash
#SBATCH --job-name=ch4_auto_resources
#SBATCH --partition=day,ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=24:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
set -euo pipefail
cd {B}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
{PY} -I -B {SCRIPT} monitor
''')
 args=['sbatch','--parsable','--output='+str(R/'logs/monitor_%j.out'),'--error='+str(R/'logs/monitor_%j.err')]
 if dep:args+=['--dependency=afterany:'+str(dep)]
 job=command(args+[str(path)]).strip().split(';')[0];append(R/'monitor_jobs.jsonl',dict(job=job,time=time.time(),after=dep));return job

def monitor():
 with (R/'monitor.lock').open('a') as f:
  try:fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
  except BlockingIOError:return
  start=time.monotonic()
  while read(R/'policy.json')['enabled']:
   try:scan()
   except Exception as e:append(R/'monitor_errors.jsonl',dict(error=repr(e),traceback=traceback.format_exc(),time=time.time()))
   if time.monotonic()-start>22*3600:
    job=launch(os.environ.get('SLURM_JOB_ID'));write(R/'successor.json',dict(job=job,time=time.time()));return
   time.sleep(45)

def check():
 assert classify('FAILED','TimeoutExpired followed by CalledProcessError(-9)',10,100)=='time'
 assert classify('OUT_OF_MEMORY','',10,100)=='memory'
 assert classify('PREEMPTED','',10,100)=='preemption_or_node'
 assert classify('FAILED','Wrong neutral setup tick',10,100) is None
 assert classify('COMPLETED','',4000,4000)=='time'
 assert memory_gb('32768M')==32 and memory_gb('4Gc',8)==32
 assert seconds('1-00:00:00')==86400
 assert partition(128,48)=='ycga,week' and partition(512,96)=='week'
 example='#!/bin/bash\n#SBATCH --mem=12G\n#SBATCH --time=23:00:00\n#SBATCH --partition=day,ycga,scavenge\nset -euo pipefail\nexport NDEM_SECONDS=82800\npython immutable.py worker "$SLURM_ARRAY_TASK_ID"\n'
 changed=rewrite(example,24,23,'day,ycga,scavenge',82800)
 assert 'NDEM_SECONDS=82800' in changed and '--mem=24G' in changed and 'worker "$SLURM_ARRAY_TASK_ID"' in changed
 changed=rewrite(example,12,47,'ycga,week',165600)
 assert 'NDEM_SECONDS=165600' in changed and '--mem=12G' in changed
 write(R/'checks.json',dict(passed=True,timeout_precedes_SIGKILL=True,preemption_not_biological_failure=True,
  unknown_errors_not_resource_retried=True,unchanged_array_index_command=True,memory_time_separate=True,time=time.time()))

if __name__=='__main__':
 mode=sys.argv[1]
 if mode=='launch':print(launch())
 elif mode=='scan':print(json.dumps(scan()))
 elif mode=='monitor':monitor()
 elif mode=='check':check()
 else:raise ValueError(mode)
