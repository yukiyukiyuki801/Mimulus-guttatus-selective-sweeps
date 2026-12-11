#!/usr/bin/env python3
"""Submit and recover the authorized 22-clade rerun, preserving cases and seeds."""
from pathlib import Path
import subprocess, json, time, os, sys, fcntl
ROOT = Path(__file__).resolve().parent.parent
BASE = ROOT.parents[1]
MODELS = ['DEC','DECJ','DIVALIKE','DIVALIKEJ','BAYAREALIKE','BAYAREALIKEJ']
PYTHON = BASE/'tools/discoal_report_env/bin/python'

def write(p, data):
    temp=p.with_suffix('.tmp');temp.write_text(json.dumps(data,indent=2)+'\n');temp.replace(p)
def read(p, default=None):
    return json.loads(p.read_text()) if p.exists() else default
def call(args):
    return subprocess.check_output([str(x) for x in args],text=True,timeout=60).strip()
def fit_case(i):
    return ROOT/f'max{2-i//18}'/'runs'/MODELS[(i%18)//3]/f'start{i%3+1}'
def done(i):
    return any((fit_case(i)/x).exists() for x in ['summary.tsv','failure.tsv'])
def submit_fit(ids, mem=2, minutes=30):
    job=call(['sbatch','--parsable',f'--array={",".join(map(str,ids))}',f'--mem={mem}G',f'--time={minutes}',
      f'--output={ROOT}/logs/fit_%A_%a.out',f'--error={ROOT}/logs/fit_%A_%a.err',ROOT/'software/worker.sbatch']).split(';')[0]
    return {str(i):dict(job=f'{job}_{i}',mem=mem,minutes=minutes,submitted=time.time()) for i in ids}
def submit_monitor():
    return call(['sbatch','--parsable','--job-name=bgb22_monitor','--partition=priority',
      '--account=prio_coughlan','--qos=prio_coughlan',
      '--cpus-per-task=1','--mem=1G','--time=01:00:00',f'--output={ROOT}/logs/monitor_%j.out',
      f'--error={ROOT}/logs/monitor_%j.err','--wrap',f'exec {PYTHON} {ROOT}/software/controller.py monitor']).split(';')[0]
def state(job):
    out=call(['sacct','-X','-n','-P','-j',job,'--format=JobID%50,State'])
    for line in out.splitlines():
        a=line.split('|')
        if a[0].strip()==job:return a[1].split()[0].rstrip('+')
    return 'UNKNOWN'
def recover(entry, stage, key):
    st=state(entry['job']); mem=entry['mem'];minutes=entry['minutes']
    if st in ['PENDING','RUNNING','COMPLETING','CONFIGURING','UNKNOWN']:return None
    if st=='OUT_OF_MEMORY':mem*=2
    elif st=='TIMEOUT':minutes*=2
    elif st in ['PREEMPTED','NODE_FAIL','BOOT_FAIL']:pass
    else:
        attention=read(ROOT/'results/attention.json',{})
        attention[f'{stage}:{key}']=dict(job=entry['job'],state=st,reason='Non-resource error; inspect logs, do not inflate resources')
        write(ROOT/'results/attention.json',attention);return None
    if mem>64 or minutes>1440:raise RuntimeError('Recovery exceeds declared feasible resources')
    if stage=='fit':new=submit_fit([int(key)],mem,minutes)[key]
    else:new=submit_finish(key,mem,minutes)
    h=read(ROOT/'design/resource_recovery.json',[]);h.append(dict(stage=stage,case=key,old=entry,new=new,cause=st));write(ROOT/'design/resource_recovery.json',h)
    return new
def submit_finish(maximum, mem=8, minutes=120):
    job=call(['sbatch','--parsable','--job-name=bgb22_dated_finish','--partition=day,ycga','--cpus-per-task=1',
      f'--mem={mem}G',f'--time={minutes}',f'--output={ROOT}/logs/finish_max{maximum}_%j.out',
      f'--error={ROOT}/logs/finish_max{maximum}_%j.err','--wrap',
      f'exec {PYTHON} {ROOT}/software/finish.py {maximum}']).split(';')[0]
    return dict(job=job,mem=mem,minutes=minutes,submitted=time.time())
def main():
    if (ROOT/'design/USER_STOPPED.json').exists():return
    if sys.argv[-1]=='start':
        if not (ROOT/'design/jobs.json').exists():write(ROOT/'design/jobs.json',submit_fit(list(range(36))))
        if not (ROOT/'design/monitor_job.json').exists():write(ROOT/'design/monitor_job.json',dict(job=submit_monitor()))
        print((ROOT/'design/monitor_job.json').read_text());return
    lock=(ROOT/'design/controller.lock').open('w');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    begun=time.time()
    while not (ROOT/'design/USER_STOPPED.json').exists():
        jobs=read(ROOT/'design/jobs.json',{}); finish=read(ROOT/'design/finish_jobs.json',{})
        complete=[i for i in range(36) if done(i)]
        # Check only unfinished work. Scheduler resource recovery is separate
        # from the nine expected max1/no-J unsupported state-space results.
        if len(complete)<36:
            for key,e in list(jobs.items()):
                if int(key) not in complete:
                    new=recover(e,'fit',key)
                    if new:jobs[key]=new
            write(ROOT/'design/jobs.json',jobs)
        for maximum,ids in [('2',range(18)),('1',range(18,36))]:
            target=ROOT/f'max{maximum}'/'results/completion.json'
            if target.exists():continue
            if all(i in complete for i in ids) and (ROOT/'design/FINISH_READY.json').exists():
                if maximum not in finish:finish[maximum]=submit_finish(maximum)
                else:
                    new=recover(finish[maximum],'finish',maximum)
                    if new:finish[maximum]=new
        write(ROOT/'design/finish_jobs.json',finish)
        status=dict(updated=time.time(),fit_cases_terminal=len(complete),fit_cases_planned=36,
            max2_complete=(ROOT/'max2/results/completion.json').exists(),max1_complete=(ROOT/'max1/results/completion.json').exists(),
            monitor_job=os.environ.get('SLURM_JOB_ID'),final_visual_review='pending')
        write(ROOT/'results/status.json',status)
        if status['max2_complete'] and status['max1_complete']:return
        if time.time()-begun>3000:
            write(ROOT/'design/monitor_job.json',dict(job=submit_monitor()));return
        time.sleep(30)
if __name__=='__main__':main()
