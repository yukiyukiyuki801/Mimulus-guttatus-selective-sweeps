# Scheduling-only helpers adapted from completed parent run; manages only this new root.
from pathlib import Path
import collections,csv,fcntl,hashlib,importlib.util,json,math,os,re,subprocess,sys,time,traceback
ROOT=Path(__file__).resolve().parents[1]
B=ROOT.parents[1]
SELF=ROOT/'software/paper_snp_audit.py'
PY=B/'tools/diploshic_env/bin/python'
ACTIVE={'RUNNING','PENDING','COMPLETING','CONFIGURING','SUSPENDED','REQUEUED','RESIZING'}

def read(p): return json.loads(Path(p).read_text())

def write(p,x):
    p=Path(p); p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_name(p.name+f'.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n'); tmp.replace(p)

def append(p,x):
    with Path(p).open('a') as f: f.write(json.dumps(x,allow_nan=False)+'\n')

def rows(p): return list(csv.DictReader(Path(p).open(),delimiter='\t'))

def table(p,rr):
    fields=list(dict.fromkeys(k for r in rr for k in r))
    with Path(p).open('w') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n')
        w.writeheader(); w.writerows(rr)

def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''):h.update(block)
    return h.hexdigest()

def module(name,p):
    s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s)
    sys.modules[name]=m;s.loader.exec_module(m);return m

def stopped(): return (ROOT/'design/USER_STOPPED.json').exists()

def verify():
    for p,h in read(ROOT/'design/source_hashes.json').items():
        assert digest(p)==h,('Frozen input changed',p)

def cases(): return read(ROOT/'design/cases.json')

def case(i): return cases()[i-1]

def directory(stage,i): return ROOT/'runs'/f'{stage}_{i:04d}'

def done(stage,i): return (directory(stage,i)/'completion.json').exists()

def run(cmd,cwd,log):
    with Path(log).open('a') as f:
        f.write(json.dumps(list(map(str,cmd)))+'\n');f.flush()
        subprocess.run(list(map(str,cmd)),cwd=cwd,stdout=f,stderr=subprocess.STDOUT,check=True)

def array_expression(ids):
    values=sorted(set(map(int,ids)));parts=[]
    if not values:return ''
    first=last=values[0]
    for i in values[1:]:
        if i==last+1:last=i;continue
        parts.append(str(first) if first==last else f'{first}-{last}');first=last=i
    parts.append(str(first) if first==last else f'{first}-{last}')
    return ','.join(parts)

def submission_batches(ids):
    # Submission-size guard only: all batches are submitted, with no % throttle.
    batches=[];current=[]
    for i in sorted(set(map(int,ids))):
        candidate=current+[i]
        if current and (len(candidate)>500 or len(array_expression(candidate))>700):
            batches.append(current);current=[i]
        else:current=candidate
    if current:batches.append(current)
    return batches

def submit(stage,ids,mem=None,hours=None,source=None,after=None,route=None):
    assert not stopped(),'User stopped'
    if route is None:
        jobs=[]
        for lane,own in [('public',ids[::2]),('priority',ids[1::2])]:
            if own:jobs.append(submit(stage,own,mem,hours,source,after,lane))
        return ':'.join(jobs)
    batches=submission_batches(ids)
    if not batches:raise ValueError('Empty job array')
    if len(batches)>1:
        return ':'.join(submit(stage,b,mem,hours,source,after,route) for b in batches)
    ids=batches[0]
    resources=module('resource_policy',B/'scripts/20261106_resource_autorecovery.py')
    defaults={'paper_snp':(12,4),'paper_demo':(6,4),'fixture':(4,1),'prep':(8,4),'pilot':(8,4),'sim':(6,12),'empirical':(12,12),'analyze':(16,8),'composite':(16,8),'compare':(12,4)}
    dm,dh=defaults.get(stage,(6,2));mem=mem or dm;hours=hours or dh
    part='priority' if route=='priority' and hours<=168 else resources.partition(mem,hours);account='prio_coughlan' if part=='priority' else 'coughlan';qos='prio_coughlan' if part=='priority' else 'normal';token=str(time.time_ns())
    path=ROOT/'jobs'/f'{stage}_{token}.sbatch'
    path.write_text(f'''#!/bin/bash
#SBATCH --job-name=haplosweep_complete_{stage}
#SBATCH --account={account}
#SBATCH --qos={qos}
#SBATCH --partition={part}
#SBATCH --cpus-per-task={30 if stage in ['empirical','paper_snp','paper_demo'] else 4 if stage in ['sim','pilot'] else 1}
#SBATCH --mem={mem}G
#SBATCH --time={hours}:00:00
#SBATCH --requeue
set -euo pipefail

cd {B}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS={30 if stage in ['empirical','paper_snp','paper_demo'] else 4 if stage in ['sim','pilot'] else 1} OMP_THREAD_LIMIT={30 if stage in ['empirical','paper_snp','paper_demo'] else 4 if stage in ['sim','pilot'] else 1} MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export OMP_WAIT_POLICY=PASSIVE GOMP_SPINCOUNT=0
export CUDA_VISIBLE_DEVICES="" TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1
export HS_CASE_SECONDS={max(300,int(hours*75))}
export CH4_NATIVE_SECONDS={max(60,int(hours*3600-600))}

{'module load BCFtools/1.21-GCC-12.2.0' if stage in ['empirical','paper_snp','paper_demo'] else ''}
export NUMBA_CACHE_DIR="${{SLURM_TMPDIR:-/tmp}}/haplosweep_complete_${{SLURM_JOB_ID}}"
{PY} -u -I -B {SELF} {stage} "$SLURM_ARRAY_TASK_ID"
''')
    args=['sbatch','--parsable','--array='+array_expression(ids),
          '--output='+str(ROOT/'logs/%x_%A_%a.out'),'--error='+str(ROOT/'logs/%x_%A_%a.err')]
    if after:args+=['--dependency=afterany:'+after]
    job=subprocess.check_output(args+[str(path)],text=True).strip().split(';')[0]
    append(ROOT/'design/jobs.jsonl',dict(job=job,stage=stage,ids=list(ids),mem=mem,hours=hours,
            source=source,time=time.time()))
    return job

def failure_reason(state,msg):
    # Tracebacks quote source code containing the string 'time_budget'; only
    # an actual exception line, scheduler timeout or timeout record qualifies.
    explicit_time=re.search(r'(?:^|\n)(?:RuntimeError: time_budget(?:\s|$)|(?:subprocess\.)?TimeoutExpired:)|DUE TO TIME LIMIT',msg,re.I)
    if state=='TIMEOUT' or explicit_time:return 'time'
    if state=='OUT_OF_MEMORY' or re.search(r'oom_kill|out.of.memory|OutOfMemoryError|MemoryError|Unable to allocate|_ArrayMemoryError',msg,re.I):return 'memory'
    if state in ['PREEMPTED','NODE_FAIL','BOOT_FAIL']:return 'preemption_or_node'
    return None


def ensure(stage,ids):
    ledger=[json.loads(x) for x in (ROOT/'design/jobs.jsonl').read_text().splitlines()] if (ROOT/'design/jobs.jsonl').exists() else []
    latest={i:j for j in ledger if j['stage']==stage for i in j['ids']}
    fresh=[i for i in ids if i not in latest and not done(stage,i)]
    if fresh:submit(stage,fresh)
    jobs=sorted({latest[i]['job'] for i in ids if i in latest and not done(stage,i)})
    attention=[]
    if jobs:
        text=subprocess.check_output(['sacct','-j',','.join(jobs),'-X','-n','-P','--format=JobID,State'],text=True)
        states={r.split('|')[0]:r.split('|')[1].split()[0].rstrip('+') for r in text.splitlines() if '|' in r}
        live=set(subprocess.check_output(['squeue','-u','ps2327','-h','-r','-o','%i'],text=True).splitlines())
        resources=module('resource_policy',B/'scripts/20261106_resource_autorecovery.py')
        for i in ids:
            if i not in latest or done(stage,i):continue
            j=latest[i];key=f'{j["job"]}_{i}';state=states.get(key,'UNKNOWN')
            if key in live or state in ACTIVE or state=='UNKNOWN':continue
            f=ROOT/'logs'/f'haplosweep_complete_{stage}_{j["job"]}_{i}.err'
            msg=f.read_text()[-12000:] if f.exists() else ''
            reason=failure_reason(state,msg)
            if reason:
                mem=j['mem']*2 if reason=='memory' else j['mem'];hours=j['hours']*2 if reason=='time' else j['hours']
                try:job=submit(stage,[i],mem,hours,key)
                except Exception as e:attention.append(dict(job=key,state=state,error=repr(e)));continue
                append(ROOT/'design/recovery.jsonl',dict(old=key,new=job,reason=reason,mem=mem,hours=hours,time=time.time(),same_case_and_seed=True))
            else:attention.append(dict(job=key,state=state,error=msg[-2000:]))
    write(ROOT/'results'/f'attention_{stage}.json',attention)
    return all(done(stage,i) for i in ids)

def launch_monitor(after=None):
    assert not stopped(),'User stopped'
    if after is not None and (ROOT/'design/monitors.jsonl').exists():
        live_ids=set(subprocess.check_output(['squeue','-u','ps2327','-h','-o','%i'],text=True).splitlines())
        for row in map(json.loads,(ROOT/'design/monitors.jsonl').read_text().splitlines()):
            if row.get('after')==str(after) and row['job'] in live_ids:return row['job']
    if after is None:
        live=subprocess.check_output(['squeue','-u','ps2327','-h','-o','%i|%j'],text=True)
        for line in live.splitlines():
            job,name=line.split('|')
            if name=='haplosweep_complete_monitor':return job
    path=ROOT/'jobs'/f'monitor_{time.time_ns()}.sbatch'
    path.write_text(f'''#!/bin/bash
#SBATCH --job-name=haplosweep_complete_monitor
#SBATCH --account=coughlan
#SBATCH --qos=normal
#SBATCH --partition=day,ycga,scavenge
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=23:00:00
#SBATCH --requeue
set -euo pipefail

cd {B}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
{PY} -u -I -B {SELF} monitor
''')
    args=['sbatch','--parsable','--output='+str(ROOT/'logs/monitor_%j.out'),'--error='+str(ROOT/'logs/monitor_%j.err')]
    if after:args+=['--dependency=afterany:'+after]
    job=subprocess.check_output(args+[str(path)],text=True).strip().split(';')[0]
    append(ROOT/'design/monitors.jsonl',dict(job=job,time=time.time(),after=after));return job
