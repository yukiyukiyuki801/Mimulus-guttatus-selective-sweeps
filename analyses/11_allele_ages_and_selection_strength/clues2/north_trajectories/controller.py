"""Durable scheduling for authorized fixed-MLE CLUES2 trajectories only."""
from pathlib import Path
import fcntl,json,os,sys,time,traceback
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'software'))
import resource_helpers as h

def gate():
    cfg=h.read(ROOT/'design/contract.json');rr=[h.read(h.directory('trajectory',i)/'completion.json') for i in cfg['first_production_case_ids']]
    errors=[]
    for r in rr:
        if r['logLR_parity_error']>5.1e-5:errors.append([r['case_id'],'frozen_likelihood_parity'])
        if abs(r['inferred_generation1_mean']-r['observed_present_frequency'])>.05:errors.append([r['case_id'],'near_present_frequency_review'])
        if not r['frequency_conditioning_preserved'] or not r['time1_is_not_present']:errors.append([r['case_id'],'time_or_conditioning'])
    result=dict(passed=not errors,cases=cfg['first_production_case_ids'],issues=errors,heartbeat=time.time())
    h.write(ROOT/'results/production_preflight.json',result);return result['passed']

def status():
    rr=[h.read(h.directory('trajectory',c['case_id'])/'completion.json') for c in h.cases() if h.done('trajectory',c['case_id'])]
    data=dict(state='running',heartbeat=time.time(),monitor_job=os.environ.get('SLURM_JOB_ID'),markers_planned=len(h.cases()),
        trajectories_complete=len(rr),constant_preferred=sum(r['preferred_model']=='constant' for r in rr),
        two_epoch_preferred=sum(r['preferred_model']=='two_epoch' for r in rr),horizon_generations=50000,
        selection_optimization_repeated=False,parent_fits_unchanged=True,frequency_intervals_conditional_on_fixed_MLE=True)
    if (ROOT/'results/completion.json').exists():data.update(h.read(ROOT/'results/completion.json'))
    h.write(ROOT/'results/status.json',data)

def monitor():
    h.verify();assert h.read(ROOT/'design/native_parity_checks.json')['passed']
    with (ROOT/'design/monitor.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:return
        start=time.monotonic()
        while not h.stopped():
            try:
                cfg=h.read(ROOT/'design/contract.json');initial=cfg['first_production_case_ids']
                if h.ensure('trajectory',initial):
                    if gate():
                        ids=[c['case_id'] for c in h.cases()]
                        if h.ensure('trajectory',ids):h.ensure('report',[1])
                    else:h.write(ROOT/'results/REVIEW_REQUIRED.json',dict(reason='production_preflight',time=time.time()))
                status()
                if (ROOT/'results/completion.json').exists():return
            except Exception as e:h.append(ROOT/'results/monitor_errors.jsonl',dict(error=repr(e),traceback=traceback.format_exc(),time=time.time()))
            if time.monotonic()-start>21*3600:h.launch_monitor(os.environ.get('SLURM_JOB_ID'));return
            time.sleep(45)

if __name__=='__main__':
    if h.stopped():print('USER_STOPPED: no submissions or analysis permitted');sys.exit(0)
    task=sys.argv[1]
    if task=='launch':
        h.verify();assert h.read(ROOT/'design/native_parity_checks.json')['passed']
        h.ensure('trajectory',h.read(ROOT/'design/contract.json')['first_production_case_ids'])
        print('Initial cases reconciled with existing live/completed work')
        print(h.launch_monitor())
    elif task=='monitor':monitor()
    elif task=='trajectory':
        import trajectory
        trajectory.run(int(sys.argv[2]))
    elif task=='report':
        import report
        report.main()
    else:raise ValueError(task)
