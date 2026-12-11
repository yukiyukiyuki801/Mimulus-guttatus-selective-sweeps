"""Resume only the user-authorized November-18 workflow.

Completed cases are immutable. Biological exhaustion/code errors are held;
only scheduler/resource interruptions trigger same-case recovery.
"""
from pathlib import Path
import collections, datetime, fcntl, json, os, subprocess, sys, time

ROOT = Path(__file__).resolve().parents[2]
HERE = ROOT / 'continuation_20261119'
STATE = HERE / 'dispatch.json'
PY = ROOT.parents[1] / 'tools/slim_origin_env/bin/python'
ACTIVE = {'RUNNING','PENDING','CONFIGURING','COMPLETING','REQUEUED','RESIZING','SUSPENDED'}
STOP = ('USER_STOPPED.json', 'STOP', 'USER_STOPPED')

def atomic(p, data):
    t = p.with_suffix('.tmp'); t.write_text(json.dumps(data, indent=2)); t.replace(p)

def run(args):
    return subprocess.run(list(map(str,args)),capture_output=True,text=True,check=True).stdout

def status(kind, i):
    if kind == 'age_compare': p=ROOT.parent/'coast_der_fixage100_200_550kb_20261119/selection/runs'/f'family_{i:05d}'/'status.json'
    elif kind == 'compression': p=ROOT.parent/'coast_der_coordinate_compression_100kb_20261119/selection/runs'/f'family_{i:05d}'/'status.json'
    elif kind == 'analysis': p=HERE/'results/analysis'/f'case_{i:05d}'/'status.json'
    elif kind == 'selection': p=ROOT/'selection/runs'/f'family_{i:05d}'/'status.json'
    else: p=ROOT/'runs'/f'case_{i:05d}'/'status.json'
    try: return json.loads(p.read_text())
    except (FileNotFoundError, json.JSONDecodeError): return {}

def recovery(state, tail, mem, hours):
    if state=='TIMEOUT':return mem,min(168,hours*2),'scheduler time limit'
    if state=='OUT_OF_MEMORY' or 'oom-kill' in tail.lower() or 'out of memory' in tail.lower():
        return mem*2,hours,'confirmed memory exhaustion'
    if state in {'PREEMPTED','NODE_FAIL','BOOT_FAIL','REVOKED'}:return mem,hours,'scheduler interruption'
    return mem,hours,None

def submit(kind, indices, mem, hours, reason, route='standard'):
    script = ROOT.parent/'coast_der_fixage100_200_550kb_20261119/software/trial.sbatch' if kind=='age_compare' else ROOT.parent/'coast_der_coordinate_compression_100kb_20261119/software/compression.sbatch' if kind=='compression' else HERE/'software/postprocess.sbatch' if kind=='analysis' else ROOT/'software'/('selection.sbatch' if kind=='selection' else 'worker_geneflow.sbatch' if kind=='geneflow' else 'worker.sbatch')
    parts='day,ycga,scavenge,week,ycga_long' if hours<=24 else 'week,ycga_long'
    account,qos='coughlan','normal'
    policy=HERE/'priority_authorization.json'
    if route=='priority':
        assert policy.exists() and json.loads(policy.read_text())['enabled']
        parts,account,qos='priority','prio_coughlan','prio_coughlan'
    stamp=datetime.datetime.now().strftime('%m%d%H%M%S')
    ordering=HERE/'gene_flow_precedence.json'
    prefer_gf=ordering.exists() and json.loads(ordering.read_text()).get('enabled') and not (HERE/'results/geneflow_comparison_complete.json').exists()
    trial=ROOT.parent/'coast_der_fixage100_200_550kb_20261119'
    prioritize_trial=(HERE/'coast_age_trial_precedence.json').exists() and not all((trial/'selection/runs'/f'family_{i:05d}'/'status.json').exists() for i in range(3))
    nice=1000 if kind=='selection' and (prefer_gf or prioritize_trial) else 0
    args=['sbatch','--parsable',f'--job-name=nsr_{kind}_{stamp}',f'--partition={parts}',
          f'--account={account}',f'--qos={qos}',f'--mem={mem}G',f'--time={hours}:00:00',
          f'--nice={nice}',
          '--cpus-per-task='+('8' if kind=='analysis' else '4'),'--requeue','--open-mode=append',
          f'--output={HERE}/logs/{kind}_%A_%a.log','--array='+','.join(map(str,indices)),script]
    jid=run(args).strip().split(';')[0]
    return dict(job=jid,kind=kind,indices=indices,mem=mem,hours=hours,reason=reason,route=route,submitted=time.time(),command=list(map(str,args)))

def cycle():
    if any((HERE/x).exists() or (ROOT/'design'/x).exists() for x in STOP): return False
    with (HERE/'controller.lock').open('a') as lock:
        try: fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError: return True
        d=json.loads(STATE.read_text()) if STATE.exists() else {'batches':[],'held':{},'plan':[]}
        # Declarative plans can be extended without replacing active writers.
        plan=json.loads((HERE/'plan.json').read_text());d['plan']=plan
        queue={}
        for line in run(['squeue','-u',os.environ.get('USER','ps2327'),'-h','-r','-o','%i|%T']).splitlines():
            key,st=line.split('|');queue[key]=st
        accounts={}
        ids=[b['job'] for b in d['batches']]
        if ids:
            for line in run(['sacct','-n','-X','-P','-j',','.join(ids),'-o','JobID,State,ExitCode']).splitlines():
                fields=line.split('|')
                if len(fields)>=3: accounts[fields[0]]=fields[1:3]
        bycase={}
        for b in d['batches']:
            for i in b['indices']:bycase[(b['kind'],i)]=b
        pending=collections.defaultdict(list);counts=collections.Counter()
        for task in plan:
            kind=task['kind']
            for i in task['indices']:
                key=f'{kind}:{i}';s=status(kind,i)
                if s.get('state')=='complete':counts[kind+'_complete']+=1;continue
                b=bycase.get((kind,i));jid=f'{b["job"]}_{i}' if b else None
                if jid in queue:counts[kind+'_'+queue[jid].lower()]+=1;continue
                if key in d['held']:counts[kind+'_held']+=1;continue
                if not b:
                    pending[(kind,task['mem'],task['hours'],'initial authorized continuation')].append(i);continue
                st,code=accounts.get(jid,['UNKNOWN',''])
                error=s.get('error','');log=HERE/'logs'/f'{kind}_{b["job"]}_{i}.log'
                tail=log.read_text(errors='replace')[-16000:] if log.exists() else ''
                if st in ACTIVE:continue
                if st=='UNKNOWN':
                    counts[kind+'_awaiting_accounting']+=1
                    continue
                if st.startswith('CANCELLED'):
                    d['held'][key]={'reason':'scheduler cancellation: preserve explicit stops','job':jid};continue
                mem,hours,reason=recovery(st,tail,b['mem'],b['hours'])
                if reason and mem<=512 and (st!='TIMEOUT' or hours>b['hours']):
                    pending[(kind,mem,hours,reason)].append(i)
                else:
                    d['held'][key]={'reason':reason or 'non-resource failure: diagnose; do not redraw','job':jid,'state':st,'exit':code,'application_error':error,'log':str(log)}
        # No array concurrency limit. Batch subdivision only bounds submit arguments.
        for (kind,mem,hours,reason),idx in pending.items():
            policy=HERE/'priority_authorization.json'
            use_priority=policy.exists() and json.loads(policy.read_text()).get('enabled')
            # Separate accounts require separate submissions; neither queue gets a concurrency cap.
            routes=[('priority',idx[::2]),('standard',idx[1::2])] if use_priority else [('standard',idx)]
            for route,selected in routes:
                for start in range(0,len(selected),500):
                    d['batches'].append(submit(kind,selected[start:start+500],mem,hours,reason,route));atomic(STATE,d)
        d['heartbeat']=datetime.datetime.now().astimezone().isoformat();d['counts']=dict(counts)
        atomic(STATE,d);atomic(HERE/'results/status.json',{'heartbeat':d['heartbeat'],'counts':dict(counts),'held':d['held'],'batch_count':len(d['batches'])})
        # Stage dependencies add cases to the same recovery mechanism.
        subprocess.run([str(PY),str(HERE/'software/stages.py')],check=True)
        subprocess.run([str(PY),str(HERE/'software/priority_stage.py')],check=True)
        report=ROOT.parent/'coast_der_coordinate_compression_100kb_20261119/software/report.py'
        if report.exists():subprocess.run([str(PY),str(report)],check=True)
        age_report=ROOT.parent/'coast_der_fixage100_200_550kb_20261119/software/report.py'
        if age_report.exists():subprocess.run([str(PY),str(age_report)],check=True)
        finished=all(status(t['kind'],i).get('state')=='complete' for t in plan for i in t['indices'])
        return not ((HERE/'results/completion.json').exists() and finished)

def main():
    started=time.time()
    while True:
        try:
            if not cycle():return
        except Exception as e:
            atomic(HERE/'results/controller_error.json',{'error':repr(e),'at':time.time(),'policy':'preserve all active work; retry controller checks after 60 seconds'})
            if '--once' in sys.argv:raise
        if '--once' in sys.argv:return
        if time.time()-started>20*3600:
            jid=run(['sbatch','--parsable',HERE/'software/monitor.sbatch']).strip()
            atomic(HERE/'results/monitor_renewal.json',{'job':jid,'at':time.time()});return
        time.sleep(60)

if __name__=='__main__':main()
