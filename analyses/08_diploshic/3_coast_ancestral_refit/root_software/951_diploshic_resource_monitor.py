#!/usr/bin/env python3
"""Persistent same-draw resource recovery and group-completion scheduling."""
import collections
import datetime
import fcntl
import importlib.util
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time

BASE=Path(os.environ.get('CH4_BASE',Path.cwd())).resolve()
ROOT=BASE/'selection_scans/diploshic_coast_anc_moments_refit_20261110'
POLICY=ROOT/'design/resource_monitor_policy.json'
STATE=ROOT/'results/resource_monitor_state.json'
PY=BASE/'tools/diploshic_env/bin/python'


def read(p):return json.loads(Path(p).read_text())


def write(p,z):
    p=Path(p);q=p.with_name(p.name+'.tmp');q.write_text(json.dumps(z,indent=2)+'\n');q.replace(p)


def controller():
    s=importlib.util.spec_from_file_location('monitored_controller',ROOT/'software/948_diploshic_single_cnn_s001.py')
    m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
    native_batch=m.batch
    def resource_floor_batch(group,label,mode,array=None,dependency=None,mem=32,hours=12,cpus=1,timeout=21600):
        p=read(POLICY)
        if mode=='simulate' and group in p.get('resource_floor_groups',[]):
            mem=max(mem,p.get('minimum_reference_memory_GB',0))
            timeout=max(timeout,p.get('minimum_reference_timeout_seconds',0))
        return native_batch(group,label,mode,array=array,dependency=dependency,mem=mem,hours=hours,cpus=cpus,timeout=timeout)
    m.batch=resource_floor_batch
    return m


def indices(spec):
    result=[]
    for token in str(spec).split('%')[0].split(','):
        if not token:continue
        if '-' in token:
            lo,hi=token.split('-');result.extend(range(int(lo),int(hi)+1))
        else:result.append(int(token))
    return result


def memory_gb(text):
    match=re.match(r'([0-9.]+)([KMGT]?)',text)
    if not match:raise ValueError(text)
    value=float(match[1]);unit=match[2] or 'M'
    return value*dict(K=1/1024**2,M=1/1024,G=1,T=1024)[unit]


def snapshot(groups):
    result=[]
    output=subprocess.check_output(['squeue','-u',os.environ.get('USER','ps2327'),'-h','-r',
        '-o','%i|%T|%j|%m|%y|%S|%R'],text=True)
    for line in output.splitlines():
        job,state,name,mem,nice,start,reason=line.split('|')
        group=next((g for g in groups if name.startswith('dshic_s001_'+g+'_')),None)
        if group:
            try:epoch=datetime.datetime.fromisoformat(start).timestamp()
            except ValueError:epoch=None
            result.append(dict(job=job,parent=job.split('_')[0],state=state,name=name,group=group,
                mem=memory_gb(mem),nice=int(nice),started=epoch,reason=reason))
    return result


def inventories(m,groups):
    jobs={};owners={};tasks={}
    for group in groups:
        p=m.prod(group)
        for stage,filename in [('reference','reference_tasks.json'),('final','final_tasks.json')]:
            if stage=='final' and not read(POLICY).get('final_test_enabled',True):continue
            f=p/'design'/filename
            if f.exists():tasks[group,stage]={z['task_id']:z for z in read(f)}
        log=p/'design/jobs.jsonl'
        if not log.exists():continue
        for line in log.read_text().splitlines():
            try:z=json.loads(line)
            except json.JSONDecodeError:continue
            script=p/'software'/(z['label']+'.sbatch')
            text=script.read_text() if script.exists() else ''
            mem=re.search(r'--mem=([0-9.]+[KMGT]?)',text)
            timeout=re.search(r'DSHIC_STANDING_TIMEOUT=(\d+)',text)
            z.update(group=group,mem=memory_gb(mem[1]) if mem else 16,
                timeout=int(timeout[1]) if timeout else 21600,submitted=script.stat().st_mtime if script.exists() else 0)
            jobs[str(z['job'])]=z
            if z['mode'] in ['simulate','simulate_final']:
                if z['mode']=='simulate_final' and not read(POLICY).get('final_test_enabled',True):continue
                stage='final' if z['mode']=='simulate_final' else 'reference'
                for task in indices(z['array']):owners[group,stage,task]=z
    return jobs,owners,tasks


def complete(path,cache):
    f=path/'completion.json'
    if not f.exists():return False
    stamp=f.stat().st_mtime_ns;key=str(f)
    if key not in cache or cache[key][0]!=stamp:
        cache[key]=(stamp,read(f).get('state')=='complete')
    return cache[key][1]


def failures(case,since=0):
    files=[f for f in [case/'progress.json',case/'completion.json'] if f.exists()]
    rows={}
    for f in sorted(files,key=lambda f:f.stat().st_mtime):
        z=read(f);z=z['rows'] if isinstance(z,dict) else z
        rows.update({r['replicate']:r for r in z})
    result=[]
    for row in rows.values():
        if row['state']=='complete':continue
        f=case/f"rep_{row['replicate']:04d}.json"
        if not f.exists() or f.stat().st_mtime<since:continue
        z=read(f)
        # The simulator wrapper itself sends SIGKILL on timeout. Its explicit
        # time_budget state takes precedence over the resulting returncode -9.
        if z.get('state')=='time_budget':result.append('time_budget')
        elif z.get('returncode')==-9:result.append('memory_kill')
        else:result.append('simulator_error')
    return result


def command(args,changes,dry):
    changes.append(args)
    if not dry:
        out=subprocess.run(args,capture_output=True,text=True)
        if out.returncode:
            # An array member can finish between the snapshot and scontrol.
            # Other members may already have been held/released successfully.
            messages=[line for line in out.stderr.splitlines() if line.strip()]
            benign=['No error','Job has already finished','Job is no longer pending',
                    'Invalid job id','Job/step already completing or completed']
            if not messages or not all(any(s in line for s in benign) for line in messages):
                raise RuntimeError(' '.join(args)+': '+out.stderr)


def tick(m,state,cache,dry=False):
    policy=read(POLICY);groups=policy['priority_order'];now=time.time()
    queue=snapshot(groups);by_id={z['job']:z for z in queue};jobs,owners,tasks=inventories(m,groups)
    primary=next((g for g in groups if not (m.prod(g)/'results/completion.json').exists()),None)
    changes=[];attention=[];pending=state.setdefault('pending_retries',{});attempts=state.setdefault('attempts',{})
    done={};locations={}
    for key,taskmap in tasks.items():
        group,stage=key;folder='final_runs' if stage=='final' else 'runs'
        for task in taskmap:
            k=(group,stage,task);locations[k]=m.prod(group)/folder/f'case_{task:04d}'
            done[k]=complete(locations[k],cache)
    # Enforce completion gates independently of the old array dependencies.
    stage_ready={key:all(done[group,stage,t] for t in taskmap)
                 for key,taskmap in tasks.items() for group,stage in [key]}
    blocked=any(z['group']==primary and z['state']=='PENDING' and
        z['reason']=='(QOSMaxMemoryPerUser)' for z in queue)
    parents=collections.defaultdict(list)
    for z in queue:parents[z['parent']].append(z)
    held=state.setdefault('held_by_monitor',{})
    for parent,entries in parents.items():
        z=entries[0];group=z['group'];mode=jobs.get(parent,{}).get('mode')
        nice=0 if group==primary else 10000+1000*groups.index(group)
        if z['nice']!=nice:command(['scontrol','update','JobId='+parent,'Nice='+str(nice)],changes,dry)
        pending_entries=[a for a in entries if a['state']=='PENDING']
        if not pending_entries:continue
        reasons=[]
        if mode in ['reference_report','final_report']:
            stage='final' if mode=='final_report' else 'reference'
            if not stage_ready.get((group,stage),False):reasons.append('wait_for_actual_case_completion')
        if group!=primary and blocked:reasons.append('priority_group_waiting_for_user_memory_quota')
        if reasons:
            if parent not in held:
                command(['scontrol','hold',parent],changes,dry);held[parent]=reasons
        elif parent in held:
            command(['scontrol','release',parent],changes,dry);held.pop(parent)
    # A failure inside a running chunk is noticed without waiting for its array.
    live={};terminal_candidates={}
    for key,owner in owners.items():
        if done.get(key,False):continue
        job=str(owner['job'])+'_'+str(key[2]);entry=by_id.get(job)
        if entry:
            live[key]=entry
            if entry['state']=='RUNNING':
                why=failures(locations[key],entry['started'] or now)
                if 'memory_kill' in why or 'time_budget' in why:
                    token='/'.join(map(str,key))
                    if token not in pending:
                        kind='memory_kill' if 'memory_kill' in why else 'time_budget'
                        command(['scancel',job],changes,dry)
                        pending[token]=dict(group=key[0],stage=key[1],task=key[2],old_job=job,
                            mem=entry['mem'],timeout=owner['timeout'],reason=kind,created=now)
        elif now-owner['submitted']>90:
            terminal_candidates[job]=key
    # Handle batch OOM, wall limits and node failures even without a progress row.
    terminal={}
    if terminal_candidates:
        ids=list(terminal_candidates)
        for first in range(0,len(ids),150):
            output=subprocess.check_output(['sacct','-j',','.join(ids[first:first+150]),'-X','-P','-n',
                '--format=JobID,State,Start'],text=True)
            for line in output.splitlines():
                fields=line.split('|')
                if len(fields)>1:
                    try:started=datetime.datetime.fromisoformat(fields[2]).timestamp()
                    except (ValueError,IndexError):started=None
                    terminal[fields[0]]=dict(state=fields[1].split()[0],started=started)
    for job,key in terminal_candidates.items():
        accounting=terminal.get(job,{});status=accounting.get('state','');owner=owners[key];token='/'.join(map(str,key))
        if status not in ['OUT_OF_MEMORY','TIMEOUT','NODE_FAIL','PREEMPTED','BOOT_FAIL','FAILED','CANCELLED','COMPLETED']:continue
        since=accounting.get('started') or owner['submitted']
        why=failures(locations[key],since)
        # Scheduler-confirmed preemption takes precedence over a SIGKILL
        # captured during shutdown; it does not establish an OOM.
        turnover=locations[key]/'chunk_turnover.json'
        progressed=(status=='COMPLETED' and not why and turnover.exists()
                    and turnover.stat().st_mtime>=since
                    and read(turnover).get('state')=='completed_replicate_turnover')
        reason='preempted' if status=='PREEMPTED' else 'memory_kill' if status=='OUT_OF_MEMORY' or 'memory_kill' in why else 'time_budget' if 'time_budget' in why else 'chunk_progress' if progressed else 'wall_limit' if status=='TIMEOUT' else 'node_or_cancel' if status in ['NODE_FAIL','BOOT_FAIL','CANCELLED'] else 'simulator_error'
        if token not in pending:pending[token]=dict(group=key[0],stage=key[1],task=key[2],old_job=job,
            mem=owner['mem'],timeout=owner['timeout'],reason=reason,created=now)
    batches=collections.defaultdict(list)
    for token,event in list(pending.items()):
        if event['stage']=='final' and not policy.get('final_test_enabled',True):
            pending.pop(token);continue
        key=(event['group'],event['stage'],event['task'])
        if done.get(key,False):pending.pop(token);continue
        if event['old_job'] in by_id:continue  # Wait for cancelled writer to stop.
        if key in live:pending.pop(token);continue
        mem=int(event['mem']);timeout=event['timeout'];reason=event['reason']
        if reason=='preempted' and now-event['created']<120:
            continue  # Allow Slurm's same-job requeue to appear in the queue.
        if reason=='memory_kill':
            mem=next((x for x in policy['memory_ladder_GB'] if x>mem),None)
            if mem is None:
                attention.append(dict(case=token,reason='OOM_at_maximum_memory'));continue
        elif reason in ['time_budget','wall_limit']:
            adapter=m.load(ROOT/'software/long_runtime_adapter_20261105.py','monitor_runtime_adapter')
            extended=adapter.next_timeout(timeout,mem)
            if extended is None:
                attention.append(dict(case=token,reason='no_longer_eligible_runtime_tier_for_memory',timeout_seconds=timeout,memory_GB=mem));continue
            timeout=extended
        elif reason=='simulator_error':
            attention.append(dict(case=token,reason='nonresource_simulator_error_needs_diagnosis'));continue
        if reason not in ['preempted','chunk_progress','time_budget','wall_limit'] and attempts.get(token,0)>=policy['max_monitor_retries_per_case']:
            attention.append(dict(case=token,reason='technical_retry_limit'));continue
        if event['stage']=='reference' and event['group'] in policy.get('resource_floor_groups',[]):
            mem=max(mem,policy.get('minimum_reference_memory_GB',0))
            timeout=max(timeout,policy.get('minimum_reference_timeout_seconds',0))
        batches[event['group'],event['stage'],mem,timeout].append((token,event))
    for (group,stage,mem,timeout),events in batches.items():
        ids=sorted(e['task'] for _,e in events)
        if not dry:
            m.guard(m.prod(group))
            label=f'monitor_{stage}_{mem}G_{timeout}s_{int(now)}'
            previous_nice=os.environ.get('SBATCH_NICE')
            os.environ['SBATCH_NICE']=str(0 if group==primary else 10000+1000*groups.index(group))
            try:
                job=m.batch(group,label,'simulate_final' if stage=='final' else 'simulate',
                    array=','.join(map(str,ids)),mem=mem,hours=max(12,(timeout+3599)//3600+1),timeout=timeout)
            finally:
                if previous_nice is None:os.environ.pop('SBATCH_NICE',None)
                else:os.environ['SBATCH_NICE']=previous_nice
            for token,event in events:
                if event['reason']=='preempted':
                    counts=state.setdefault('preemption_recoveries',{})
                    counts[token]=counts.get(token,0)+1
                elif event['reason']=='chunk_progress':
                    counts=state.setdefault('completed_replicate_turnovers',{})
                    counts[token]=counts.get(token,0)+1
                    attempts[token]=0
                elif event['reason']=='time_budget':
                    counts=state.setdefault('runtime_extensions',{})
                    counts[token]=counts.get(token,0)+1
                else:attempts[token]=attempts.get(token,0)+1
                pending.pop(token)
            event=dict(time=now,group=group,stage=stage,memory_GB=mem,timeout=timeout,job=job,tasks=ids,
                       same_parameters_and_seeds=True)
            with (ROOT/'results/resource_monitor_events.jsonl').open('a') as out:out.write(json.dumps(event)+'\n')
            print(json.dumps(event),flush=True)
        changes.append(['same_draw_retry',group,stage,str(mem),str(len(ids))])
    # Release held reports only when all original and repaired chunks are ready.
    for (group,stage),ready in stage_ready.items():
        if not ready:continue
        finished=(m.prod(group)/('design/training_submission.json' if stage=='reference' else 'results/completion.json')).exists()
        mode='reference_report' if stage=='reference' else 'final_report'
        exists=any(z['group']==group and jobs.get(z['parent'],{}).get('mode')==mode for z in queue)
        if not finished and not exists and not dry:
            m.batch(group,'monitor_ready_'+stage+'_'+str(int(now)),mode,mem=16,cpus=4,hours=4)
    if not policy.get('final_test_enabled',True):
        reporting=state.setdefault('reporting_retries',{})
        for group in groups:
            root=m.prod(group)
            if (root/'results/completion.json').exists():continue
            if not (root/'results/frozen_classifier.json').exists() or not (root/'results/frozen_empirical_probabilities.npz').exists():continue
            if any(z['group']==group and jobs.get(z['parent'],{}).get('mode') in ['evaluation_report','final_report'] for z in queue):continue
            # A local/manual recovery can hold the same reporting lock.
            folder=root/'results/evaluation1500';folder.mkdir(exist_ok=True)
            with (folder/'report.lock').open('a') as report_lock:
                try:fcntl.flock(report_lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
                except BlockingIOError:continue
            if reporting.get(group,0)>=3:
                attention.append(dict(group=group,reason='heldout_reporting_requires_review'));continue
            if not dry:
                m.batch(group,'monitor_heldout_report_'+str(int(now)),'evaluation_report',mem=16,cpus=4,hours=4)
                reporting[group]=reporting.get(group,0)+1
    state.update(heartbeat_unix=now,primary_group=primary,group_queue={g:dict(collections.Counter(z['state'] for z in queue if z['group']==g)) for g in groups},
        changes=changes,attention=attention,all_groups_complete=primary is None,enabled=policy['enabled'])
    state.pop('last_monitor_error',None)
    if not dry:write(STATE,state)
    return state


def start(dependency=None):
    previous=ROOT/'design/resource_monitor_submission.json'
    if previous.exists() and dependency is None:
        old=read(previous)['job']
        q=subprocess.run(['squeue','-h','-j',old],capture_output=True,text=True)
        if q.stdout.strip():
            print('Monitor already queued/running:',old,flush=True);return
    root=ROOT/'software';root.mkdir(exist_ok=True)
    script=root/'resource_monitor.sbatch'
    script.write_text(f'''#!/bin/bash
#SBATCH --job-name=dshic_resource_monitor
#SBATCH --partition=day,ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=24:00:00
#SBATCH --requeue
set -euo pipefail
export CH4_BASE={BASE} OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$CH4_BASE"
{PY} -I -B {ROOT}/software/951_diploshic_resource_monitor.py monitor
''')
    command=['sbatch','--parsable','--output='+str(ROOT/'results/resource_monitor_%j.out'),
        '--error='+str(ROOT/'results/resource_monitor_%j.err')]
    if dependency:command+=['--dependency=afterany:'+str(dependency)]
    job=subprocess.check_output(command+[str(script)],text=True).strip().split(';')[0]
    write(ROOT/'design/resource_monitor_submission.json',dict(job=job,submitted_unix=time.time(),persistent_Slurm_job=True,requires_no_interactive_session=True))
    print('Monitor submitted:',job,flush=True)


def monitor():
    m=controller();state=read(STATE) if STATE.exists() else {};cache={};start_time=time.monotonic()
    with (ROOT/'results/resource_monitor.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:return
        while read(POLICY)['enabled']:
            try:state=tick(m,state,cache)
            except Exception as error:
                state.update(last_monitor_error=repr(error),heartbeat_unix=time.time());write(STATE,state);print(repr(error),flush=True)
            if state.get('all_groups_complete'):return
            if time.monotonic()-start_time>23*3600:
                start(dependency=os.environ.get('SLURM_JOB_ID'));return
            time.sleep(read(POLICY)['interval_seconds'])


if __name__=='__main__':
    if sys.argv[1]=='start':start()
    elif sys.argv[1]=='monitor':monitor()
    elif sys.argv[1] in ['once','dry-run']:
        state=read(STATE) if STATE.exists() else {}
        try:result=tick(controller(),state,{},dry=sys.argv[1]=='dry-run')
        except Exception as error:
            if sys.argv[1]=='once':
                state.update(last_monitor_error=repr(error));write(STATE,state)
            raise
        print(json.dumps({k:result[k] for k in ['primary_group','group_queue','changes','attention']},indent=2))
    else:raise ValueError(sys.argv[1])
