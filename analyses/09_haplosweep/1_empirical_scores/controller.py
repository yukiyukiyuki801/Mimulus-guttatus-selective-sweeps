from pathlib import Path
import sys,os,time,fcntl
sys.path.insert(0,str(Path(__file__).resolve().parent))
import resource_helpers as H

def prep(i):
    from inputs import prep as fn
    fn(i)
def fixture(i):
    from fixtures import fixture as fn
    fn(i)
def select(i):
    from prepare import select_radius
    select_radius(i)
def pilot(i):
    from scoring import pilot as fn
    fn(i)
def sim(i):
    from scoring import sim as fn
    fn(i)
def empirical(i):
    from scoring import empirical as fn
    fn(i)
def analyze(i):
    from analyze import analyze as fn
    fn(i)
def composite(i):
    from analyze_composite import analyze as fn
    fn(i)
def compare(i):
    from report import compare as fn
    fn(i)

def gate():
    import pandas as pd
    parts=[H.read(H.directory('pilot',i)/'completion.json') for i in range(1,7)]
    mode='whole_chromosome' if all(p['full_context_score_parity'] for p in parts) else 'matched_contexts'
    H.write(H.ROOT/'design/empirical_mode.json',dict(mode=mode,broad_vs550kb_parity_pass=mode=='whole_chromosome',
        per_group_results=parts,matched_context_fallback_preserves_native_scores=True))
    b=pd.concat([pd.read_csv(H.directory('pilot',i)/'benchmarks.tsv',sep='\t') for i in range(1,7)],ignore_index=True)
    b.to_csv(H.ROOT/'results/benchmarks.tsv',sep='\t',index=False)
    pd.concat([pd.read_csv(H.directory('pilot',i)/'context_parity.tsv',sep='\t') for i in range(1,7)],ignore_index=True).to_csv(H.ROOT/'results/context_parity.tsv',sep='\t',index=False)

def tick():
    H.verify();H.ensure('prep',list(range(1,15)));H.ensure('fixture',[1])
    if all(H.done('prep',j) for j in range(1,15)) and H.done('fixture',1):H.ensure('select',[1])
    if H.done('select',1) and H.done('fixture',1):H.ensure('pilot',list(range(1,7)))
    if all(H.done('pilot',j) for j in range(1,7)):
        if not (H.ROOT/'design/empirical_mode.json').exists():gate()
        H.ensure('sim',[c['id'] for c in H.cases()]);H.ensure('empirical',list(range(1,85)))
    groups=H.read(H.ROOT/'design/contract.json')['groups'];ec=H.read(H.ROOT/'design/empirical_cases.json')
    if (H.ROOT/'design/report_code_hashes.json').exists():
        for i,g in enumerate(groups,1):
            if all(H.done('sim',c['id']) for c in H.cases() if c['group']==g) and all(H.done('empirical',c['id']) for c in ec if c['group']==g):H.ensure('analyze',[i])
        for i in range(1,7):
            if H.done('analyze',i):H.ensure('composite',[i])
        if all(H.done('analyze',j) and H.done('composite',j) for j in range(1,7)):H.ensure('compare',[1])
    status=dict(state='complete' if H.done('compare',1) else 'running',time=time.time(),
        prep_chromosomes=sum(H.done('prep',j) for j in range(1,15)),fixture=H.done('fixture',1),
        pilot_groups=sum(H.done('pilot',j) for j in range(1,7)),sim_batches=sum(H.done('sim',c['id']) for c in H.cases()),
        sim_batches_total=len(H.cases()),empirical_chromosomes=sum(H.done('empirical',j) for j in range(1,85)),
        groups_analyzed=sum(H.done('analyze',j) for j in range(1,7)),report_code_ready=(H.ROOT/'design/report_code_hashes.json').exists())
    status['composite_groups_analyzed']=sum(H.done('composite',j) for j in range(1,7))
    H.write(H.ROOT/'results/status.json',status)
    if H.done('compare',1):H.write(H.ROOT/'results/completion.json',status);return True
    return False

if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='launch':
        with (H.ROOT/'design/controller.lock').open('a') as f:
            fcntl.flock(f,fcntl.LOCK_EX);done=tick()
        if not done:print('Monitor',H.launch_monitor(),flush=True)
    elif mode=='monitor':
        began=time.time();successor=None
        while not H.stopped():
            with (H.ROOT/'design/controller.lock').open('a') as f:
                fcntl.flock(f,fcntl.LOCK_EX)
                try:
                    if tick():break
                    if successor is None and os.environ.get('SLURM_JOB_ID'):successor=H.launch_monitor(after=os.environ['SLURM_JOB_ID'])
                except Exception as e:H.write(H.ROOT/'results/monitor_attention.json',dict(error=repr(e),time=time.time()))
            if time.time()-began>22*3600:break
            time.sleep(60)
    else:
        if H.stopped():raise RuntimeError('User stopped')
        i=int(sys.argv[2]);out=H.directory(mode,i);out.mkdir(parents=True,exist_ok=True)
        with (out/'writer.lock').open('a') as f:
            fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
            if not H.done(mode,i):globals()[mode](i)
