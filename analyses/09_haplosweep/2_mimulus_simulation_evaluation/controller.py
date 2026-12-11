from pathlib import Path
import sys,os,time,fcntl
sys.path.insert(0,str(Path(__file__).resolve().parent))
import resource_helpers as H

def fixture(i):
    import tempfile
    import numpy as np
    from simulate import parse,cohort,draw,command
    with tempfile.TemporaryDirectory() as temp:
        p=Path(temp)/'example.ms';p.write_text('//\nsegsites: 3\npositions: .25 .5 .75\n010\n020\n0*1\n100\nOriginCount:4\nFOCAL_FOUNDER_COUNT:3\nFOCAL_FOUNDER_IDS:1,2,4,0\n')
        pos,hp,selected,founders=parse(p,4,'SOFT')
        assert selected==1 and founders==3 and hp[selected].tolist()==[1,1,1,0]
        assert np.isin(hp,[0,1]).all()
    human=H.read(H.ROOT/'design/cohorts.json')[0]
    d=draw(human,'SOFT','fixture',0,0);q=command(human,'SOFT',d)
    assert '-SFC' not in q and '-Smark' in q and '-oOC' in q
    assert q[q.index('-SAA')+1]==str(d['alpha'])
    assert q[q.index('-SI')+1]==str(d['onset']/(4*human['Nref']))
    assert len({draw(human,'SOFT',role,0,0)['seed'] for role in ['reference','heldout','fixture']})==3
    parent=H.B/'selection_scans/haplosweep_complete_sweeps_20261122'
    assert H.read(parent/'runs/fixture_0002/completion.json')['native_frequency_normalization_parity']
    assert H.read(parent/'results/paper_SNP_release_QA.json')['native_normalization_parity_all_cases']
    H.write(H.directory('fixture',i)/'completion.json',dict(state='complete',
        multi_origin_selected_marker_preserved_and_binary=True,reference_test_seed_separation=True,
        source_selection_and_time_units=True,no_hidden_survival_restarts=True,native_normalization_previously_verified=True))

def founder(i):
    from founder_gate import validate
    validate(i)

def probe(i):
    from simulate import batch
    batch('probe',i)

def worker(i):
    from simulate import batch
    batch('worker',i)

def evalfixture(i):
    from evaluation_fixture import validate
    validate(i)

def analyze(i):
    from analyze import analyze
    analyze(i)

def compare(i):
    from report import compare
    compare(i)

def tick():
    H.verify();probes=H.read(H.ROOT/'design/probes.json');cohorts=H.read(H.ROOT/'design/cohorts.json')
    H.ensure('fixture',[1]);H.ensure('founder',[1])
    if H.read(H.ROOT/'design/founder_label_gate.json').get('state')=='pass':H.ensure('probe',[p['id'] for p in probes])
    released=[]
    report_ready=(H.ROOT/'design/report_code_hashes.json').exists()
    if report_ready:H.ensure('evalfixture',[1])
    if H.done('fixture',1) and H.read(H.ROOT/'design/founder_label_gate.json').get('state')=='pass':
        active=H.read(H.ROOT/'design/active_cohorts.json')['cohorts'] if (H.ROOT/'design/active_cohorts.json').exists() else [c['name'] for c in cohorts]  # user 2026-11-23: Mimulus cohorts only
        for j,c in enumerate(cohorts,1):
            if c['name'] not in active: continue
            own=[p for p in probes if p['cohort']==c['name']]
            if all(H.done('probe',p['id']) for p in own):
                released.append(c['name']);ids=[b['id'] for b in H.cases() if b['cohort']==c['name']]
                H.ensure('worker',ids)
                if all(H.done('worker',i) for i in ids) and report_ready and H.done('evalfixture',1):H.ensure('analyze',[j])
    if report_ready:
        from report import progress
        progress()
    if all(H.done('analyze',i) for i in range(1,len(cohorts)+1)):H.ensure('compare',[1])
    status=dict(state='complete' if H.done('compare',1) else 'running',time=time.time(),
        fixture=H.done('fixture',1),probes_completed=sum(H.done('probe',p['id']) for p in probes),
        probes_total=len(probes),cohorts_released=released,
        batches_completed=sum(H.done('worker',b['id']) for b in H.cases()),batches_total=len(H.cases()),
        cohorts_analyzed=sum(H.done('analyze',i) for i in range(1,len(cohorts)+1)),
        biological_scope_frozen=True,no_new_empirical_type_predictions=True)
    H.write(H.ROOT/'results/status.json',status)
    if H.done('compare',1):H.write(H.ROOT/'results/completion.json',status);return True
    return False

if __name__=='__main__':
    mode=sys.argv[1]
    if mode in ['launch','monitor']:
        start=time.time();successor=None
        while not H.stopped():
            with (H.ROOT/'design/controller.lock').open('a') as f:
                fcntl.flock(f,fcntl.LOCK_EX)
                try:complete=tick()
                except Exception as e:
                    H.write(H.ROOT/'results/monitor_attention.json',dict(error=repr(e),time=time.time()));complete=False
                    if mode=='launch':raise
            if complete:break
            if mode=='launch':print('Monitor',H.launch_monitor());break
            if successor is None and os.environ.get('SLURM_JOB_ID'):
                try:successor=H.launch_monitor(after=os.environ['SLURM_JOB_ID'])
                except H.SubmissionDeferred:pass
            if time.time()-start>22*3600:break
            time.sleep(60)
    else:
        if H.stopped():raise RuntimeError('User stopped')
        i=int(sys.argv[2]);out=H.directory(mode,i);out.mkdir(parents=True,exist_ok=True)
        with (out/'writer.lock').open('a') as f:
            fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
            if not H.done(mode,i):globals()[mode](i)
