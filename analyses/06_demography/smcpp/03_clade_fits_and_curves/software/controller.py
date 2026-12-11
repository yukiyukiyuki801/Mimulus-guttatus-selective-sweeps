from common import *
import fcntl,sys,time,traceback,math,re

ACTIVE={'RUNNING','PENDING','CONFIGURING','COMPLETING','REQUEUED','SUSPENDED','RESIZING'}
TERMINAL={'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','PREEMPTED','NODE_FAIL','BOOT_FAIL','DEADLINE'}

def status(c):return R/f'results/cases/{c["key"]}.json'
def command(cmd):return subprocess.run(cmd,capture_output=True,text=True,check=True).stdout.strip()
def allocation(stage):
    return {'encode':dict(mem=4,hours=4,cpus=1),'assemble':dict(mem=4,hours=2,cpus=1),'fit':dict(mem=32,hours=24,cpus=30),'tune':dict(mem=32,hours=24,cpus=30),'select':dict(mem=2,hours=1,cpus=1),'summary':dict(mem=4,hours=2,cpus=1),'plot':dict(mem=8,hours=4,cpus=1),'cache':dict(mem=64,hours=168,cpus=30)}[stage].copy()

def recover(state,a):
    b=a.copy()
    if state=='OUT_OF_MEMORY':b['mem']*=2
    elif state=='TIMEOUT':
        if b['hours']>=168:return None
        b['hours']=min(168,b['hours']*2)
    elif state not in {'PREEMPTED','NODE_FAIL','BOOT_FAIL'}:return None
    return b if b['mem']<=256 else None

def add_cases(new):
    cases=read(R/'design/cases.json');keys={x['key'] for x in cases}
    for c in new:
        if c['key'] not in keys:cases.append(dict(c,id=len(cases)+1));keys.add(c['key'])
    write(R/'design/cases.json',cases)

def checkpoint_progress(case):
    """Read-only count of completed native M-steps; ignore initialization."""
    if case['stage'] not in {'fit','tune'}:return 0
    d=case['dataset'];out=R/f'work/{"fits" if case["stage"]=="fit" else "regularization"}/{d}'
    if case['stage']=='tune':out=out/f'rp{case["regularization"]}'
    cfg=read(R/'design/contract.json');points=set()
    for p in out.glob('.model.iter*.json'):
        try:
            z=read(p);m=z['model'];hs=z['hidden_states']
            valid=z['alpha']==cfg['window_size'] and m['pid']==d and set(hs)=={d} and len(hs[d])>2
            valid=valid and math.isfinite(float(z['rho'])) and z['rho']>0 and math.isfinite(float(m['N0'])) and m['N0']>0 and all(math.isfinite(float(v)) for v in m['y'])
            if valid:points.add(int(re.search(r'iter(\d+)',p.name)[1]))
        except (ValueError,KeyError,TypeError,OSError):continue
    return max((i for i in points if 0<i<cfg['em_iterations'] and i-1 in points),default=0)

def capped_checkpoint_retry(state,allocation,case,job):
    if state!='TIMEOUT' or allocation['hours']<168:return None
    current=checkpoint_progress(case)
    if current>job.get('checkpoint_index_at_submission',0):
        # Keep the feasible seven-day job allocation and resume only the
        # remaining original M-steps. This is progress, not a blind retry.
        return allocation.copy()
    return None

def launch(indices,a):
    assert indices and not stopped()
    batch=seed(str(time.time_ns())+str(indices));mapping=R/f'design/batches/{batch}.json';write(mapping,indices)
    script=mapping.with_suffix('.sh')
    script.write_text(f'''#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS={a['cpus']} MKL_NUM_THREADS=1
export PYTHONWARNINGS="ignore:pkg_resources is deprecated:UserWarning"
exec {PYTHON} {Path(__file__).resolve()} worker {mapping} "$SLURM_ARRAY_TASK_ID" {a['mem']}
''')
    job=command(['sbatch','--parsable','--account=prio_coughlan','--qos=prio_coughlan','--partition=priority',
                 '--nice=1000',f'--cpus-per-task={a["cpus"]}',f'--mem={a["mem"]}G',f'--time={a["hours"]}:00:00',
                 f'--array=1-{len(indices)}','--job-name=smcpp_representative','--output='+str(R/'logs/worker_%A_%a.out'),
                 '--error='+str(R/'logs/worker_%A_%a.err'),str(script)]).split(';')[0]
    by={x['id']:x for x in read(R/'design/cases.json')}
    return [dict(case=i,job=f'{job}_{j}',allocation=a,submitted=time.time(),generation=1,checkpoint_index_at_submission=checkpoint_progress(by[i])) for j,i in enumerate(indices,1)]

def advance():
    if stopped():return
    cases=read(R/'design/cases.json');by={x['id']:x for x in cases}
    jobs=read(R/'design/jobs.json') if (R/'design/jobs.json').exists() else [];latest={x['case']:x for x in jobs}
    live={}
    for line in command(['squeue','-u','ps2327','-h','-r','-o','%i|%T']).splitlines():
        z=line.split('|');live[z[0]]=z[1]
    missing=[j['job'] for i,j in latest.items() if not status(by[i]).exists() and j['job'] not in live]
    acct={}
    for i in range(0,len(missing),200):
        for line in command(['sacct','-n','-P','-j',','.join(missing[i:i+200]),'--format=JobID%80,State,ExitCode,MaxRSS,Elapsed']).splitlines():
            z=line.split('|')
            if z[0] in missing:acct[z[0]]=z
    pending=[];held=[];recoveries=[]
    for c in cases:
        if status(c).exists():continue
        if c['stage']=='assemble' and not all(status(x).exists() for x in cases if x['stage']=='encode'):continue
        if c['stage'] in {'tune','fit','select'} and not (R/'inputs/completion.json').exists():continue
        if c['stage']=='summary' and not all((R/f'results/cases/fit_{d["id"]}.json').exists() for d in read(R/'design/datasets.json')):
            continue
        j=latest.get(c['id'])
        if j is None:
            a=allocation(c['stage'])
            pending.append((c['id'],a,1));continue
        if j['job'] in live or j['job'] not in acct:continue
        aa=acct[j['job']];state=aa[1].split()[0].split('+')[0]
        if state not in TERMINAL:continue
        if state in {'FAILED','COMPLETED'}:
            paths=[R/f'logs/worker_{j["job"]}.err',R/f'logs/{c["key"]}.native.log']
            text=''.join(p.read_text(errors='replace')[-8000:] for p in paths if p.exists())
            if any(s in text for s in ['MemoryError','std::bad_alloc','oom-kill','oom_kill']):state='OUT_OF_MEMORY'
        a=recover(state,j['allocation'])
        capped_progress_resume=False
        if a is None:
            a=capped_checkpoint_retry(state,j['allocation'],c,j);capped_progress_resume=a is not None
        # Bounded retry for the documented reporting-code repair only.
        repairs=read(R/'design/reporting_repair_20261115/retry_jobs.json') if (R/'design/reporting_repair_20261115/retry_jobs.json').exists() else {}
        if j['job'] in repairs and state=='FAILED':a=j['allocation'].copy()
        if a is not None and j['generation']<12:
            pending.append((c['id'],a,j['generation']+1))
            recoveries.append(dict(case=c['key'],old_job=j['job'],state=state,accounting=aa,old_allocation=j['allocation'],new_allocation=a,preserve_input_and_native_seed=True,capped_checkpoint_resume=capped_progress_resume,completed_M_steps=checkpoint_progress(c)))
        else:held.append(dict(case=c['key'],job=j['job'],state=state))
    grouped={}
    for i,a,g in pending:grouped.setdefault(tuple(sorted(a.items())),[]).append((i,g))
    for ak,items in grouped.items():
        new=launch([i for i,g in items],dict(ak))
        for j,(_,g) in zip(new,items):j['generation']=g
        jobs+=new;write(R/'design/jobs.json',jobs)
    if recoveries:
        p=R/'results/resource_recovery.json';write(p,(read(p) if p.exists() else [])+recoveries)
    stages={}
    for c in cases:
        a=stages.setdefault(c['stage'],dict(planned=0,complete=0));a['planned']+=1;a['complete']+=status(c).exists()
    done=lambda s:s in stages and stages[s]['complete']==stages[s]['planned']
    datasets=read(R/'design/datasets.json');keys={c['key'] for c in cases};new=[]
    for d in datasets:
        name=d['id']
        if name in read(R/'design/contract.json')['replacement_scope'] and (R/'inputs/completion.json').exists():
            for rp in [4,5,6]:
                if f'tune_{name}_rp{rp}' not in keys:new.append(dict(stage='tune',key=f'tune_{name}_rp{rp}',dataset=name,regularization=rp))
        if 'select_'+name not in keys and all((R/f'results/cases/tune_{name}_rp{rp}.json').exists() for rp in [4,5,6]):
            new.append(dict(stage='select',key='select_'+name,dataset=name))
        if 'fit_'+name not in keys and (R/f'results/cases/select_{name}.json').exists():
            new.append(dict(stage='fit',key='fit_'+name,dataset=name))
    if new:add_cases(new)
    all_final=all((R/f'results/cases/fit_{d["id"]}.json').exists() for d in datasets)
    if all_final and 'summary' not in stages:add_cases([dict(stage='summary',key='summary')])
    # Complete comparison sets can be drawn while unrelated histories finish.
    datasets=read(R/'design/datasets.json');plot_cases=[];keys={c['key'] for c in cases}
    for scope,kind in [('six_groups','six_group'),('three_clades','three_clade'),('species','species')]:
        ids=[d['id'] for d in datasets if d['kind']==kind]
        if 'plot_'+scope not in keys and all((R/f'results/cases/fit_{name}.json').exists() for name in ids):
            plot_cases.append(dict(stage='plot',key='plot_'+scope,scope=scope))
    available_species=[d['id'] for d in datasets if d['kind']=='species' and (R/f'results/cases/fit_{d["id"]}.json').exists()]
    if 0<len(available_species)<9:
        partial_key='plot_species_completed_'+str(seed(':'.join(available_species)))
        if partial_key not in keys:plot_cases.append(dict(stage='plot',key=partial_key,scope='species_completed'))
    if done('summary') and 'plot_all' not in keys:plot_cases.append(dict(stage='plot',key='plot_all',scope='all'))
    if plot_cases:add_cases(plot_cases)
    write(R/'results/status.json',dict(time=time.time(),monitor=os.environ.get('SLURM_JOB_ID'),state='held_errors' if held else 'running',stages=stages,held=held,running_or_queued=sum(j['job'] in live for j in latest.values()),native_sparse_gate=(R/'design/fixtures/native_sparse_gate.json').exists()))

def submit_monitor():
    p=R/'design/monitor.sh'
    p.write_text(f'''#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec {PYTHON} {Path(__file__).resolve()} monitor
''')
    job=command(['sbatch','--parsable','--account=prio_coughlan','--qos=prio_coughlan','--partition=priority',
                 '--cpus-per-task=1','--mem=2G','--time=23:00:00','--job-name=smcpp_representative_monitor',
                 '--output='+str(R/'logs/monitor_%j.out'),'--error='+str(R/'logs/monitor_%j.err'),str(p)]).split(';')[0]
    write(R/'design/monitor_submission.json',dict(job=job,time=time.time()));return job

def worker(mapping,index,mem):
    verify();assert not stopped();case=read(R/'design/cases.json')[read(mapping)[index-1]-1]
    if status(case).exists():return
    lock_path=R/f'work/{case["key"]}.lock'
    with lock_path.open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        try:
            import input,native
            if case['stage']=='tune':result=native.fit(case,mem)
            elif case['stage']=='select':result=native.select(case)
            elif case['stage']=='encode':result=input.encode(case['task'])
            elif case['stage']=='assemble':result=input.assemble()
            elif case['stage']=='fit':result=native.fit(case,mem)
            elif case['stage']=='summary':result=native.summarize()
            elif case['stage']=='plot':result=native.figures(case)
            elif case['stage']=='cache':result=native.cache(case,mem)
            else:raise ValueError(case)
            write(status(case),dict(result,case=case['key'],job=os.environ.get('SLURM_JOB_ID'),time=time.time()))
        except Exception:
            write(R/f'results/failures/{case["key"]}.json',dict(time=time.time(),traceback=traceback.format_exc()));raise

if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='worker':worker(Path(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]))
    elif mode=='launch':verify();print(submit_monitor())
    elif mode=='advance':verify();advance()
    elif mode=='monitor':
        begin=time.time()
        with (R/'design/monitor.lock').open('w') as lock:
            try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError:sys.exit(0)
            while not stopped():
                verify()
                try:advance()
                except Exception:write(R/'results/monitor_error.json',dict(time=time.time(),traceback=traceback.format_exc()))
                if (R/'results/completion.json').exists():break
                if time.time()-begin>20*3600:submit_monitor();break
                time.sleep(45)
    else:raise ValueError(mode)
