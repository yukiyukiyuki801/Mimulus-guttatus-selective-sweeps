"""Pair-scoped scheduling with same-case resource recovery and no array caps."""
from pathlib import Path
import collections,csv,fcntl,hashlib,importlib.util,json,os,re,subprocess,sys,time
EXT=Path(__file__).resolve().parents[1];B=EXT.parents[1]
SELF=EXT/'software/controller.py';PY=B/'tools/slim_candidate_env/bin/python'
ROOT=None;PAIR=None
ACTIVE={'RUNNING','PENDING','COMPLETING','CONFIGURING','SUSPENDED','REQUEUED','RESIZING'}
def read(p):return json.loads(Path(p).read_text())
def write(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);q=p.with_name(p.name+f'.{os.getpid()}.tmp');q.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n');q.replace(p)
def append(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('a') as f:f.write(json.dumps(x,allow_nan=False)+'\n')
def rows(p):return list(csv.DictReader(Path(p).open(),delimiter='\t'))
def table(p,rows):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);keys=list(dict.fromkeys(k for q in rows for k in q))
 with p.open('w') as f:w=csv.DictWriter(f,keys,delimiter='\t');w.writeheader();w.writerows(rows)
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for chunk in iter(lambda:f.read(4194304),b''):h.update(chunk)
 return h.hexdigest()
def module(name,p):
 s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
def stopped():return (EXT/'design/USER_STOPPED.json').exists() or (ROOT/'design/USER_STOPPED.json').exists()
def dependency_hold():
 p=ROOT/'design/WAIT_FOR_FSC.json'
 return p.exists() and not all(Path(q).exists() for q in read(p)['release_markers'])
def verify():
 for p,h in read(ROOT/'design/source_hashes.json').items():assert digest(p)==h,('Bound source changed',p)
 for x in read(ROOT/'design/input_identity.json'):
  p=Path(x['path']);s=p.stat();assert s.st_size==x['bytes'] and s.st_mtime_ns==x['mtime_ns'],('Input changed',p)
def directory(stage,i):return ROOT/'runs'/f'{stage}_{i:05d}'
def done(stage,i):return (directory(stage,i)/'completion.json').exists()
def cases():return read(ROOT/'design/cases.json')
def case(i):return cases()[i-1]
def run(cmd,cwd,log):
 with Path(log).open('a') as f:f.write(json.dumps(list(map(str,cmd)))+'\n');f.flush();subprocess.run(list(map(str,cmd)),cwd=cwd,stdout=f,stderr=subprocess.STDOUT,check=True)
def array(ids):
 ids=sorted(set(ids));out=[];first=last=ids[0]
 for i in ids[1:]:
  if i==last+1:last=i;continue
  out.append(str(first) if first==last else f'{first}-{last}');first=last=i
 out.append(str(first) if first==last else f'{first}-{last}');return ','.join(out)
def submit(stage,ids,mem=None,hours=None,source=None):
 assert not stopped()
 assert not dependency_hold(),'Scientific workers wait for the user-requested FSC point dependency'
 if len(ids)>450:
  return ':'.join(submit(stage,ids[k:k+450],mem,hours,source) for k in range(0,len(ids),450))
 specs={'input':(16,4,23),'mask':(8,1,6),'initial':(16,1,23),'coalescence':(64,32,23),'markers':(4,1,6),'mapping':(4,1,4),'age':(8,1,6),'dating_report':(4,1,4),'final_report':(8,1,4)}
 mm,cpus,hh=specs[stage];mem=mem or mm;hours=hours or hh
 policy=module('relate_resource_policy',B/'scripts/20261106_resource_autorecovery.py');partition=policy.partition(mem,hours)
 command=f'set -euo pipefail\ncd {B}\nexport PATH=/vast/palmer/apps/avx2/software/Java/11.0.16/bin:$PATH\nexport RELATE_MEMORY_GB={mem} OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1\nexport NUMBA_CACHE_DIR="${{SLURM_TMPDIR:-/tmp}}/rcs_{PAIR}_${{SLURM_JOB_ID}}"\nexec {PY} -u -I -B {SELF} {stage} {PAIR} "$SLURM_ARRAY_TASK_ID"'
 args=['sbatch','--parsable','--account=coughlan','--partition='+partition,'--requeue','--nice=1000',f'--cpus-per-task={cpus}',f'--mem={mem}G',f'--time={hours}:00:00','--array='+array(ids),f'--job-name=rcs_{PAIR}_{stage}',f'--output={ROOT}/logs/%x_%A_%a.out',f'--error={ROOT}/logs/%x_%A_%a.err','--wrap',command]
 job=subprocess.check_output(args,text=True).strip().split(';')[0];append(ROOT/'design/jobs.jsonl',dict(job=job,stage=stage,ids=ids,mem=mem,hours=hours,cpus=cpus,source=source,time=time.time()));return job
def ensure(stage,ids):
 if dependency_hold():return False
 if not ids:return True
 ledger=[json.loads(x) for x in (ROOT/'design/jobs.jsonl').read_text().splitlines()] if (ROOT/'design/jobs.jsonl').exists() else []
 latest={i:q for q in ledger if q['stage']==stage for i in q['ids']};fresh=[i for i in ids if i not in latest and not done(stage,i)]
 if fresh:submit(stage,fresh)
 jobs=sorted({latest[i]['job'] for i in ids if i in latest and not done(stage,i)});attention=[]
 if jobs:
  states={}
  text=subprocess.check_output(['sacct','-X','-n','-P','-j',','.join(jobs),'--format=JobID,State,ExitCode'],text=True)
  for row in text.splitlines():
   a=row.split('|')
   if len(a)>=3:states[a[0]]=(a[1].split()[0].rstrip('+'),a[2])
  live=set(subprocess.check_output(['squeue','-u','ps2327','-h','-r','-o','%i'],text=True).splitlines())
  for i in ids:
   if i not in latest or done(stage,i):continue
   q=latest[i];jid=f'{q["job"]}_{i}';state,code=states.get(jid,('UNKNOWN',''))
   if jid in live or state in ACTIVE or state=='UNKNOWN':continue
   p=ROOT/'logs'/f'rcs_{PAIR}_{stage}_{q["job"]}_{i}.err';error=p.read_text()[-8000:] if p.exists() else ''
   heldfile=ROOT/'design/dependency_hold_cancellations.json';heldjobs={x['job'] for x in read(heldfile)} if heldfile.exists() else set()
   skipped=directory(stage,i)/'dependency_wait.json';was_skipped=skipped.exists() and read(skipped).get('job')==jid
   reason='dependency_hold' if jid in heldjobs or was_skipped else 'time' if state=='TIMEOUT' or re.search(r'DUE TO TIME LIMIT|TimeoutExpired|time_budget',error,re.I) else 'memory' if state=='OUT_OF_MEMORY' or re.search(r'oom_kill|out.of.memory|MemoryError|Unable to allocate|Java heap space|OutOfMemoryError',error,re.I) else 'interruption' if state in ['PREEMPTED','NODE_FAIL','BOOT_FAIL','REVOKED'] else None
   if reason:
    mem=q['mem']*2 if reason=='memory' else q['mem'];hours=q['hours']*2 if reason=='time' else q['hours']
    try:new=submit(stage,[i],mem,hours,jid)
    except Exception as e:attention.append(dict(job=jid,error=repr(e)));continue
    append(ROOT/'design/recovery.jsonl',dict(old=jid,new=new,reason=reason,mem=mem,hours=hours,time=time.time(),same_case_seed=True))
   else:attention.append(dict(job=jid,state=state,exit=code,error=error[-2500:]))
 write(ROOT/f'results/attention_{stage}.json',attention);return all(done(stage,i) for i in ids)
def launch_monitor(after=None):
 if not after:
  live=subprocess.check_output(['squeue','-u','ps2327','-h','-o','%i|%j|%T'],text=True)
  for row in live.splitlines():
   job,name,state=row.split('|')
   if name==f'rcs_{PAIR}_monitor' and state in ACTIVE:return job
 args=['sbatch','--parsable','--account=prio_coughlan','--qos=prio_coughlan','--partition=priority','--cpus-per-task=1','--mem=2G','--time=23:00:00',f'--job-name=rcs_{PAIR}_monitor',f'--output={ROOT}/logs/monitor_%j.out',f'--error={ROOT}/logs/monitor_%j.err']
 if after:args+=['--dependency=afterany:'+str(after)]
 args+=['--wrap',f'cd {B}\nexport OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1\nexec {PY} -u -I -B {SELF} monitor {PAIR}']
 job=subprocess.check_output(args,text=True).strip().split(';')[0];append(ROOT/'design/monitors.jsonl',dict(job=job,time=time.time(),after=after));return job
