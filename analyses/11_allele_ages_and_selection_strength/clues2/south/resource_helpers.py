"""Pair-owned Slurm scheduling; same-case resource-only recovery."""
from pathlib import Path
import csv,json,hashlib,importlib.util,sys,os,time,subprocess,re
ROOT=Path(__file__).resolve().parents[1];B=ROOT.parents[1];PY=B/'tools/clues2_env/bin/python';SELF=ROOT/'software/controller.py'
ACTIVE={'RUNNING','PENDING','COMPLETING','CONFIGURING','SUSPENDED','REQUEUED','RESIZING'}
def read(p):return json.loads(Path(p).read_text())
def write(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);q=p.with_name(p.name+f'.{os.getpid()}.tmp');q.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n');q.replace(p)
def append(p,x):
 with Path(p).open('a') as f:f.write(json.dumps(x,allow_nan=False)+'\n')
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def rows(p):return list(csv.DictReader(Path(p).open(),delimiter='\t'))
def table(p,rr):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);fields=list(dict.fromkeys(k for r in rr for k in r))
 with p.open('w') as f:w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rr)
def module(name,p):
 s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
def stopped():return (ROOT/'design/USER_STOPPED.json').exists()
def verify():
 for p,h in read(ROOT/'design/source_hashes.json').items():assert digest(p)==h,('Bound source changed',p)
def cases():return read(ROOT/'design/cases.json')
def case(i):return cases()[i-1]
def directory(stage,i):return ROOT/'runs'/f'{stage}_{i:04d}'
def done(stage,i):return (directory(stage,i)/'completion.json').exists()
def run(cmd,cwd,log):
 with Path(log).open('a') as f:f.write(json.dumps(list(map(str,cmd)))+'\n');f.flush();subprocess.run(list(map(str,cmd)),cwd=cwd,stdout=f,stderr=subprocess.STDOUT,check=True)
def array_expression(ids):
 values=sorted(set(ids));out=[];first=last=values[0]
 for i in values[1:]:
  if i==last+1:last=i;continue
  out.append(str(first) if first==last else f'{first}-{last}');first=last=i
 out.append(str(first) if first==last else f'{first}-{last}');return ','.join(out)
def submit(stage,ids,mem=None,hours=None,source=None):
 assert not stopped()
 if len(ids)>450:return ':'.join(submit(stage,ids[k:k+450],mem,hours,source) for k in range(0,len(ids),450))
 specs={'audit':(24,1,4),'subtree':(8,1,4),'coalescence':(64,32,23),'prepare':(8,1,6),'fit':(4,1,4),'selection_report':(4,1,2),'trajectory_fixture':(8,1,2),'trajectory':(4,1,6),'trajectory_report':(12,1,8)}
 mm,cpus,hh=specs[stage];mem=mem or mm;hours=hours or hh;pair=read(ROOT/'design/contract.json')['pair']
 policy=module('cscl_policy',B/'scripts/20261106_resource_autorecovery.py');part=policy.partition(mem,hours)
 cmd=f'set -euo pipefail\ncd {B}\nexport OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1\nexport NUMBA_CACHE_DIR="${{SLURM_TMPDIR:-/tmp}}/cscl_{pair}_${{SLURM_JOB_ID}}"\nexec {PY} -u -I -B {SELF} {stage} "$SLURM_ARRAY_TASK_ID"'
 job=subprocess.check_output(['sbatch','--parsable','--account=coughlan','--partition='+part,'--requeue','--nice=1000',f'--cpus-per-task={cpus}',f'--mem={mem}G',f'--time={hours}:00:00','--array='+array_expression(ids),f'--job-name=cscl_{pair}_{stage}',f'--output={ROOT}/logs/%x_%A_%a.out',f'--error={ROOT}/logs/%x_%A_%a.err','--wrap',cmd],text=True).strip().split(';')[0]
 append(ROOT/'design/jobs.jsonl',dict(job=job,stage=stage,ids=ids,mem=mem,hours=hours,cpus=cpus,source=source,time=time.time()));return job
def ensure(stage,ids):
 if not ids:return True
 ledger=[json.loads(x) for x in (ROOT/'design/jobs.jsonl').read_text().splitlines()] if (ROOT/'design/jobs.jsonl').exists() else [];latest={i:q for q in ledger if q['stage']==stage for i in q['ids']};fresh=[i for i in ids if i not in latest and not done(stage,i)]
 if fresh:submit(stage,fresh)
 jobs=sorted({latest[i]['job'] for i in ids if i in latest and not done(stage,i)});attention=[]
 if jobs:
  raw=subprocess.check_output(['sacct','--array','-X','-n','-P','-j',','.join(jobs),'--format=JobID,State'],text=True);states={a[0]:a[1].split()[0].rstrip('+') for line in raw.splitlines() if len(a:=line.split('|'))>=2}
  live=set(subprocess.check_output(['squeue','-u','ps2327','-h','-r','-o','%i'],text=True).splitlines())
  for i in ids:
   if i not in latest or done(stage,i):continue
   q=latest[i];jid=f'{q["job"]}_{i}';state=states.get(jid,'UNKNOWN')
   if jid in live or state in ACTIVE or state=='UNKNOWN':continue
   pair=read(ROOT/'design/contract.json')['pair'];p=ROOT/'logs'/f'cscl_{pair}_{stage}_{q["job"]}_{i}.err';msg=p.read_text()[-12000:] if p.exists() else ''
   reason='time' if state=='TIMEOUT' or re.search('DUE TO TIME LIMIT|time_budget|TimeoutExpired',msg,re.I) else 'memory' if state=='OUT_OF_MEMORY' or re.search('MemoryError|Unable to allocate|oom.kill|out.of.memory',msg,re.I) else 'interruption' if state in ['PREEMPTED','NODE_FAIL','BOOT_FAIL','REVOKED'] else None
   if reason:
    mem=q['mem']*2 if reason=='memory' else q['mem'];hours=q['hours']*2 if reason=='time' else q['hours']
    try:new=submit(stage,[i],mem,hours,jid)
    except Exception as e:attention.append(dict(job=jid,error=repr(e)));continue
    append(ROOT/'design/recovery.jsonl',dict(old=jid,new=new,reason=reason,mem=mem,hours=hours,same_case_seed=True,time=time.time()))
   else:attention.append(dict(job=jid,state=state,error=msg[-2000:]))
 path=ROOT/f'results/attention_{stage}.json';previous=read(path) if path.exists() else [];current_jobs={f'{latest[i]["job"]}_{i}' for i in ids if i in latest};attention=[x for x in previous if x.get('job') not in current_jobs]+attention;write(path,attention);return all(done(stage,i) for i in ids)
def launch_monitor(after=None):
 pair=read(ROOT/'design/contract.json')['pair']
 if not after:
  for line in subprocess.check_output(['squeue','-u','ps2327','-h','-o','%i|%j'],text=True).splitlines():
   j,n=line.split('|')
   if n==f'cscl_{pair}_monitor':return j
 args=['sbatch','--parsable','--account=prio_coughlan','--qos=prio_coughlan','--partition=priority','--cpus-per-task=1','--mem=2G','--time=23:00:00',f'--job-name=cscl_{pair}_monitor',f'--output={ROOT}/logs/monitor_%j.out',f'--error={ROOT}/logs/monitor_%j.err']
 if after:args+=['--dependency=afterany:'+str(after)]
 args+=['--wrap',f'cd {B}\nexport OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1\nexec {PY} -u -I -B {SELF} monitor'];job=subprocess.check_output(args,text=True).strip().split(';')[0];append(ROOT/'design/monitors.jsonl',dict(job=job,time=time.time(),after=after));return job
