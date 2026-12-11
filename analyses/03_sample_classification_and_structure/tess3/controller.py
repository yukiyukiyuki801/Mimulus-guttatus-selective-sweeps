from pathlib import Path
import sys,time,os,fcntl,traceback
ROOT=Path(__file__).resolve().parents[1];B=ROOT.parents[1];sys.path.insert(0,str(ROOT/'software'))
import resource_helpers as h
ENV=B/'herodotools/biogeobears_23tips_AD_single_region_20261027/r_runtime_env.sh'
def fit(i):
    h.verify();out=h.directory('fit',i);out.mkdir(parents=True,exist_ok=True)
    with (out/'writer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if h.done('fit',i):return
        h.run(['bash','-c','source "$1"; export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1; Rscript "$2" "$3" "$4"','TESS3',ENV,ROOT/'software/fit.R',ROOT,str(i)],B,out/'fit.log')
        assert h.done('fit',i)
def monitor():
    h.verify()
    with (ROOT/'design/monitor.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:return
        start=time.monotonic()
        while not h.stopped():
            try:
                if h.ensure('fit',range(1,11)):h.ensure('report',[1])
                h.write(ROOT/'results/status.json',dict(state='running',heartbeat=time.time(),monitor_job=os.environ.get('SLURM_JOB_ID'),
                    fits_planned=10,fits_complete=sum(h.done('fit',i) for i in range(1,11)),K=3,individuals=662,SNPs=120365,known_contaminants_excluded=5))
                if (ROOT/'results/completion.json').exists():return
            except Exception as e:h.append(ROOT/'results/monitor_errors.jsonl',dict(time=time.time(),error=repr(e),traceback=traceback.format_exc()))
            if time.monotonic()-start>21*3600:h.launch_monitor(os.environ.get('SLURM_JOB_ID'));return
            time.sleep(45)
if __name__=='__main__':
    if h.stopped():print('USER_STOPPED');sys.exit(0)
    stage=sys.argv[1]
    if stage=='launch':
        h.verify();assert h.read(ROOT/'design/native_API_fixture.json')['passed'];h.ensure('fit',range(1,11));print('monitor',h.launch_monitor())
    elif stage=='monitor':monitor()
    elif stage=='fit':fit(int(sys.argv[2]))
    elif stage=='report':
        import report
        report.main()
    else:raise ValueError(stage)
