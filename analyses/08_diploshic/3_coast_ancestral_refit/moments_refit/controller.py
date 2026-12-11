#!/usr/bin/env python3
"""Isolated same-SFS Coastal ancestral moments optimization/profile audit.

Never changes an existing background, reference simulation, classifier or stop.
"""
from pathlib import Path
import argparse, collections, csv, fcntl, hashlib, importlib.util, json, os
import shutil, subprocess, time, traceback
import numpy as np
import moments

BASE = Path(os.environ.get('CH4_BASE', Path.cwd())).resolve()
ROOT = BASE/'selection_scans/coast_anc_singlepop_moments_stability_20261109'
SCRIPT = ROOT/'software/controller.py'
PY = BASE/'tools/coast_demography_env/bin/python'
GROUP = 'coast_anc_node997'
SOURCE = BASE/'selection_scans/diploshic_literature_priors_20261030/groups'/GROUP
PRODUCTION = BASE/'selection_scans/diploshic_single_cnn_s001_20261101/groups'/GROUP/'production'
MU = 1.5e-8
NAMES = {'constant': [], 'two_epoch': ['nu_recent', 'T_recent'],
         'three_epoch': ['nu_old', 'nu_recent', 'T_old', 'T_recent']}
TERMINAL_RESOURCE = {'OUT_OF_MEMORY': 'memory', 'TIMEOUT': 'time',
                     'PREEMPTED': 'preemption', 'NODE_FAIL': 'node'}

def read(p): return json.loads(Path(p).read_text())
def write(p, x):
    p = Path(p); p.parent.mkdir(parents=True, exist_ok=True)
    q = p.with_name(p.name+f'.{os.getpid()}.tmp')
    q.write_text(json.dumps(x, indent=2, allow_nan=False)+'\n'); q.replace(p)
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def table(p, rr):
    if not rr: return
    keys = list(dict.fromkeys(k for r in rr for k in r))
    with Path(p).open('w') as f:
        w = csv.DictWriter(f, keys, delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rr)
def load(name, p):
    spec = importlib.util.spec_from_file_location(name, p)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
def bounds(model):
    return (np.array([.001 if k.startswith('nu') else .0001 for k in NAMES[model]]),
            np.array([1000 if k.startswith('nu') else 30 for k in NAMES[model]]))
def pars(d): return np.array([d['parameters'][k] for k in NAMES[d['model']]])
def spectrum(model, p, ns, dt=.02):
    # Exact original 871 one-dimensional implementation, including epoch order.
    fs = moments.Spectrum(moments.LinearSystem_1D.steady_state_1D(int(ns[0])))
    if model == 'two_epoch': fs.integrate([p[0]], p[1], dt_fac=dt)
    elif model == 'three_epoch':
        fs.integrate([p[0]], p[2], dt_fac=dt)
        fs.integrate([p[1]], p[3], dt_fac=dt)
    return fs
def data():
    return (moments.Spectrum.from_file(str(ROOT/'inputs/fit.fs')),
            moments.Spectrum.from_file(str(ROOT/'inputs/heldout.fs')),
            read(ROOT/'inputs/input_provenance.json'))
def eligible(d):
    return d.get('state') == 'complete' and d['optimizer_converged'] and abs(d['dt_halving_ll_change']) <= 2
def verify():
    for p, h in read(ROOT/'design/bindings.json').items():
        assert sha(p) == h, ('Input/source changed', p)
def history(p, theta, L):
    n = theta/(4*MU*L)
    if len(p) == 4:
        return dict(root_Ne=n, recent_Ne=n*p[1], intermediate_Ne=n*p[0],
                    recent_change_age=2*n*p[3], old_change_age=2*n*(p[2]+p[3]),
                    intermediate_duration=2*n*p[2], intermediate_duration_over_2Ne=p[2]/p[0])
    return dict(root_Ne=n, recent_Ne=n*p[0] if len(p) else n,
                intermediate_Ne=None, recent_change_age=2*n*p[1] if len(p) else None,
                old_change_age=None, intermediate_duration=None, intermediate_duration_over_2Ne=None)
def jitter(p, rng, fold=2):
    lo, hi = bounds('three_epoch' if len(p) == 4 else 'two_epoch')
    return np.clip(p*np.exp(rng.uniform(-np.log(fold),np.log(fold),len(p))), lo*1.00001, hi/1.00001)

def prepare():
    assert not (ROOT/'design/prepared.json').exists(), 'Already prepared'
    for d in ['design','inputs','results','fits','profiles','logs','software/jobs']:
        (ROOT/d).mkdir(parents=True, exist_ok=True)
    src = SOURCE/'moments/demography'/GROUP
    inputs = []
    for n in ['fit.fs','heldout.fs','input_provenance.json']:
        shutil.copy2(src/n, ROOT/'inputs'/n); inputs.append(src/n)
    for p, n in [(SOURCE/'results/selected_moments.json','selected_moments.json'),
                 (SOURCE/'design/mask_donors.json','mask_donors.json'),
                 (SOURCE/'design/group_profile.json','group_profile.json'),
                 (SOURCE/'results/neutral_comparison.json','original_neutral_comparison.json'),
                 (PRODUCTION/'design/background.json','production_background.json')]:
        shutil.copy2(p, ROOT/'inputs'/n); inputs.append(p)
    shutil.copy2(SOURCE/'software/871_diploshic_single_clade_moments.py',ROOT/'software/original_871.py')
    shutil.copy2(SOURCE/'software/native_statistics.py',ROOT/'software/original_native_statistics.py')
    orig = [read(p) for p in src.glob('*/start_*/result.json')]
    write(ROOT/'inputs/original_fits.json',orig)
    train, held, meta = data(); selected=read(ROOT/'inputs/selected_moments.json')['fit']
    assert read(ROOT/'inputs/production_background.json')['history'] == selected['history']
    original=load('original_871',ROOT/'software/original_871.py')
    checks=[]
    for model in NAMES:
        best=max([r for r in orig if r['model']==model and eligible(r)],key=lambda r:r['fit_poisson_ll'])
        p=pars(best); native=original.spectrum(model,p,train.sample_sizes)
        ours=spectrum(model,p,train.sample_sizes)
        assert np.array_equal(ours.data,native.data)
        theta=float(moments.Inference.optimal_sfs_scaling(ours,train))
        ll=float(moments.Inference.ll(ours*theta,train))
        assert abs(ll-best['fit_poisson_ll'])<1e-7
        dts={str(dt):float(moments.Inference.ll(spectrum(model,p,train.sample_sizes,dt)*theta,train)) for dt in [.02,.01,.005,.0025]}
        checks.append(dict(model=model,original_ll=best['fit_poisson_ll'],reproduced_ll=ll,timestep_ll=dts))
    # Independently reconstruct the native projection from cached donor genotypes.
    st=load('native_projector',ROOT/'software/original_native_statistics.py')
    donor_hashes={}; reconstructed=[]
    for role,expected,L in [('train',train,meta['fit_callable_bp']),('early_stop',held,meta['heldout_callable_bp'])]:
        raw=np.zeros(21); lens=0; count=0
        for d in read(ROOT/'inputs/mask_donors.json'):
            if d['role']!=role: continue
            path=Path(d['path']); donor_hashes[str(path)]=sha(path)
            with np.load(path) as z:
                g=z['genotypes']; pp=z['positions']; mask=np.unpackbits(z['callable_mask_packed'])[:550000].astype(bool)
            # Independent hypergeometric formula, in addition to native projector.
            from scipy.special import gammaln
            valid=(g>=0).all(2)&(g<=1).all(2); n=2*valid.sum(1); k=np.where(valid[:,:,None],g,0).sum((1,2))
            ok=n>=20; independent_mask=mask.copy(); independent_mask[pp[~ok]]=False
            pairs,counts=np.unique(np.column_stack([n[ok],k[ok]]),axis=0,return_counts=True)
            rebuilt=np.zeros(21)
            for (nn,kk),c in zip(pairs,counts):
                for j in range(21):
                    if j<=kk and 20-j<=nn-kk:
                        logc=lambda a,b: gammaln(a+1)-gammaln(b+1)-gammaln(a-b+1)
                        rebuilt[j]+=c*np.exp(logc(kk,j)+logc(nn-kk,20-j)-logc(nn,20))
            rebuilt[0]+=int(independent_mask.sum())-int(ok.sum())
            native,_,_,native_mask=st.project(g,pp,mask)
            assert np.array_equal(independent_mask,native_mask)
            assert np.allclose(rebuilt,native,rtol=1e-10,atol=1e-6)
            raw+=native; lens+=int(native_mask.sum()); count+=1
        fs=moments.Spectrum(raw,pop_ids=[GROUP]).fold()
        assert lens==L and np.array_equal(np.ma.getmaskarray(fs),np.ma.getmaskarray(expected))
        assert np.allclose(fs.data,expected.data,rtol=1e-12,atol=1e-7)
        reconstructed.append(dict(role=role,contexts=count,callable_bp=lens,independent_projector_pass=True))
    write(ROOT/'design/donor_hashes.json',donor_hashes)
    tasks=[]
    for model,total in [('three_epoch',100),('two_epoch',50)]:
        old=sorted([r for r in orig if r['model']==model and eligible(r)],key=lambda r:-r['fit_poisson_ll'])
        for i in range(1,total+1):
            seed=202611090871+len(tasks)+1; rng=np.random.default_rng(seed)
            warm=25 if model=='three_epoch' else 10
            if i<=warm:
                p=pars(old[0]) if i==1 else jitter(pars(old[0]),rng); mode='original_best_basin'
            elif model=='three_epoch' and i<=50:
                p=jitter(pars(old[1+(i-26)%(len(old)-1)]),rng); mode='other_original_basins'
            else:
                lo,hi=bounds(model); p=np.exp(rng.uniform(np.log(lo),np.log(hi))); mode='full_original_support'
            tasks.append(dict(task_id=len(tasks)+1,model=model,p0=p.tolist(),seed=seed,initialization=mode))
    write(ROOT/'design/multistart_tasks.json',tasks)
    C=4*MU*meta['fit_callable_bp']; p=pars(selected); theta=selected['theta_fit']; middle=theta/C*p[0]
    q=np.array([theta,p[1],p[2],p[3]])
    profiled=spectrum('three_epoch',[middle*C/q[0],q[1],q[2],q[3]],train.sample_sizes)*q[0]
    assert abs(float(moments.Inference.ll(profiled,train))-selected['fit_poisson_ll'])<1e-7
    write(ROOT/'design/prepared.json',dict(state='prepared',moments_version=moments.__version__,native_likelihood_reproduction=checks,
          source_SFS_reconstructed_exactly=True,donor_reconstruction=reconstructed,physical_Ne_profile_equivalence=True,
          original_selected_recovered_by_one_of_12_starts=True,production_history_identical=True))
    write(ROOT/'design/contract.json',dict(group=GROUP,scope='Independent same-input optimization and physical-middle-Ne profile audit',
          additional_starts={'three_epoch':100,'two_epoch':50},profile_fixed_middle_Ne=[1e5,3e5,1e6,3e6,1e7,3e7,1e8,middle,3e8,1e9],
          profile_starts_per_value=8,refinements={'three_epoch':10,'two_epoch':5},data=meta,
          bounds={'nu':[.001,1000],'each_epoch_duration_2Nroot':[.0001,30]},mutation_scale='theta=4*root_diploid_Ne*mu*fit_callable_bp',
          objective='Original folded Poisson composite likelihood;analytic profiled theta for unrestricted fits;equivalent explicitly optimized theta at fixed physical middle Ne',
          optimization='moments1.6.1 log-L-BFGS-B;initial epsilon.001,maxiter1000 with2000 continuation on iteration limit;top fits refined epsilon1e-5,pgtol1e-7;dt.02 primary and.01/.005/.0025 fixed-parameter checks',
          profile_method='Reoptimize theta,nu_recent,T_old,T_recent;derive nu_old=4*mu*L*fixed_middle_Ne/theta and enforce original nu bounds via theta bounds. Original epoch ordering and all bounds retained.',
          interpretation='Optimization sensitivity and conditional composite-likelihood profiles,not confidence intervals or a posterior;not neutral-model validation or authority to replace production background',
          literature=['https://momentsld.github.io/moments/sfs/inference.html'],
          adaptation='Start counts and fixed physical-Ne grid are audit choices;previous verified native model/likelihood retained',
          production_changed=False,artificial_concurrency_cap=False))
    paths=inputs+[SCRIPT,ROOT/'software/original_871.py',ROOT/'software/original_native_statistics.py']+list((ROOT/'inputs').iterdir())
    write(ROOT/'design/bindings.json',{str(p):sha(p) for p in paths if p.is_file()})
    original_report()
    print(json.dumps(read(ROOT/'design/prepared.json'),indent=2))

def original_report():
    rr=read(ROOT/'inputs/original_fits.json'); rows=[]; summary={}
    for r in rr:
        row=dict(model=r['model'],start=r['start'],eligible=eligible(r),converged=r['optimizer_converged'],
                 ll=r['fit_poisson_ll'],heldout_ll=r['heldout_poisson_ll'],dt_ll=r['dt_halving_ll_change'],**r['parameters'])
        row.update(history(pars(r),r['theta_fit'],data()[2]['fit_callable_bp']));rows.append(row)
    for model in NAMES:
        a=[r for r in rr if r['model']==model and eligible(r)];best=max(a,key=lambda r:r['fit_poisson_ll'])
        summary[model]=dict(starts=sum(r['model']==model for r in rr),eligible=len(a),best_ll=best['fit_poisson_ll'],
             best_heldout_ll=best['heldout_poisson_ll'],within_2_ll=sum(best['fit_poisson_ll']-r['fit_poisson_ll']<=2 for r in a),
             AIC=2*(len(pars(best))+1)-2*best['fit_poisson_ll'])
    table(ROOT/'results/original_starts.tsv',rows);write(ROOT/'results/original_audit.json',summary)

def task_result(stage,i): return ROOT/('profiles' if stage=='profile' else 'fits')/f'{stage}_{i:03d}.json'
def run_task(stage,index):
    verify(); task=read(ROOT/f'design/{stage}_tasks.json')[index-1]; dest=task_result(stage,index)
    if dest.exists():return
    with dest.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if dest.exists(): return
        fit(task,dest,stage)

def fit(task,dest,stage):
    train,held,meta=data(); L=meta['fit_callable_bp']; C=4*MU*L
    start=time.monotonic();calls=0;model=task['model']; profile=stage=='profile'
    epsilon=1e-5 if stage in ['refine','profile'] else .001
    p0=np.array(task['p0']); lo,hi=bounds(model)
    if profile:
        middle=task['fixed_middle_Ne'];lo=np.array([middle*C/1000,.001,.0001,.0001]);hi=np.array([middle*C/.001,1000,30,30])
    p0=np.clip(p0,lo*1.0000001,hi/1.0000001)
    def model_func(q,ns):
        nonlocal calls
        calls+=1
        if calls%50==0:write(dest.with_suffix('.progress.json'),dict(evaluations=calls,seconds=time.monotonic()-start,parameters=list(map(float,q))))
        if profile:return spectrum(model,[middle*C/q[0],q[1],q[2],q[3]],ns)*q[0]
        return spectrum(model,q,ns)
    try:
        attempts=[];q=p0
        for maxiter in [1000,2000]:
            q,_,opt=moments.Inference.optimize_log_lbfgsb(q,train,model_func,lower_bound=lo,upper_bound=hi,
                maxiter=maxiter,epsilon=epsilon,pgtol=1e-7 if epsilon<.001 else 1e-5,
                multinom=not profile,full_output=True,verbose=0)
            warn=int(opt['warnflag']);attempts.append(dict(warnflag=warn,task=str(opt.get('task')),iterations=int(opt['nit']),epsilon=epsilon))
            if warn!=1:break
        if profile: theta=float(q[0]);p=np.array([middle*C/q[0],q[1],q[2],q[3]])
        else:
            p=q;theta=float(moments.Inference.optimal_sfs_scaling(spectrum(model,p,train.sample_sizes),train))
        fs=spectrum(model,p,train.sample_sizes); ll=float(moments.Inference.ll(fs*theta,train))
        dts={str(dt):float(moments.Inference.ll(spectrum(model,p,train.sample_sizes,dt)*theta,train)) for dt in [.02,.01,.005,.0025]}
        h=history(p,theta,L); names=NAMES[model];bl,bh=bounds(model)
        if profile:assert abs(h['intermediate_Ne']/middle-1)<1e-10
        assert np.isfinite([ll,theta]+list(dts.values())).all() and theta>0
        result=dict(state='complete',stage=stage,task=task,model=model,parameters=dict(zip(names,map(float,p))),theta_fit=theta,
            fit_poisson_ll=ll,heldout_poisson_ll=float(moments.Inference.ll(fs*theta*meta['heldout_callable_bp']/L,held)),
            dt_halving_ll_change=dts['0.01']-ll,timestep_ll=dts,optimizer_converged=warn==0,optimizer_warnflag=warn,
            optimizer_attempts=attempts,history={k:float(v) if v is not None else None for k,v in h.items()},
            near_bound={k:bool(v<=a*1.01 or v>=b/1.01) for k,v,a,b in zip(names,p,bl,bh)},
            AIC=2*(len(p)+1)-2*ll,seconds=time.monotonic()-start,evaluations=calls)
        np.savez_compressed(dest.with_suffix('.sfs.npz'),fit=np.asarray(fs*theta),heldout=np.asarray(fs*theta*meta['heldout_callable_bp']/L),mask=np.ma.getmaskarray(fs))
    except Exception as e:
        result=dict(state='code_error',task=task,error=repr(e),traceback=traceback.format_exc(),seconds=time.monotonic()-start)
    write(dest,result)
    if result['state']!='complete':raise RuntimeError(result['error'])

def stage_results(stage):
    return [read(task_result(stage,t['task_id'])) for t in read(ROOT/f'design/{stage}_tasks.json') if task_result(stage,t['task_id']).exists()]
def build_followup(stage):
    if (ROOT/f'design/{stage}_tasks.json').exists():return
    starts=stage_results('multistart');tasks=[]
    if stage=='refine':
        for model,n in [('three_epoch',10),('two_epoch',5)]:
            good=sorted([r for r in starts if r['model']==model and eligible(r)],key=lambda r:-r['fit_poisson_ll'])[:n]
            assert good
            for r in good:tasks.append(dict(task_id=len(tasks)+1,model=model,p0=pars(r).tolist(),parent_multistart=r['task']['task_id']))
    else:
        rr=starts+stage_results('refine');three=sorted([r for r in rr if r['model']=='three_epoch' and eligible(r)],key=lambda r:-r['fit_poisson_ll'])
        assert three;C=4*MU*data()[2]['fit_callable_bp']
        for fixed in read(ROOT/'design/contract.json')['profile_fixed_middle_Ne']:
            for j in range(8):
                seed=202611099000+len(tasks);rng=np.random.default_rng(seed)
                r=three[0] if j<4 else three[min(j-3,len(three)-1)]
                p=pars(r);q=np.array([r['theta_fit'],p[1],p[2],p[3]])
                if j in [1,2,3,5,6]:q*=np.exp(rng.uniform(-np.log(2),np.log(2),4))
                elif j==7:
                    q[0]*=np.exp(rng.uniform(-np.log(4),np.log(4)));q[1:]=np.exp(rng.uniform(np.log([.001,.0001,.0001]),np.log([1000,30,30])))
                tasks.append(dict(task_id=len(tasks)+1,model='three_epoch',fixed_middle_Ne=fixed,p0=q.tolist(),seed=seed,initialization='best_nuisance_anchors_and_perturbations' if j<7 else 'global_nuisance'))
    write(ROOT/f'design/{stage}_tasks.json',tasks)

def batch(stage,ids=None,mem=2,hours=4,dependency=None,recovery=None):
    monitor=stage=='monitor';stamp=time.time_ns();p=ROOT/f'software/jobs/{stage}_{stamp}.sbatch'
    partition='priority' if monitor else ('day,ycga' if hours<=24 else 'week,ycga_long')
    account='#SBATCH --account=prio_coughlan\n#SBATCH --qos=prio_coughlan\n' if monitor else ''
    p.write_text(f'''#!/bin/bash
#SBATCH --job-name=coastanc_moments_{stage}
#SBATCH --partition={partition}
{account}#SBATCH --cpus-per-task=1
#SBATCH --mem={mem}G
#SBATCH --time={hours}:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
set -euo pipefail
export CH4_BASE={BASE} OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd {BASE}
{PY} -I -B {SCRIPT} {'monitor' if monitor else 'worker '+stage+' "$SLURM_ARRAY_TASK_ID"'}
''')
    cmd=['sbatch','--parsable','--output='+str(ROOT/'logs/%x_%A_%a.out'),'--error='+str(ROOT/'logs/%x_%A_%a.err')]
    if ids:cmd+=['--array='+','.join(map(str,ids))]
    if dependency:cmd+=['--dependency=afterany:'+str(dependency)]
    job=subprocess.check_output(cmd+[str(p)],text=True).strip().split(';')[0]
    r=dict(job=job,stage=stage,ids=ids,mem_GB=mem,hours=hours,submitted=time.time(),recovery=recovery)
    with (ROOT/'design/jobs.jsonl').open('a') as f:f.write(json.dumps(r)+'\n')
    return job
def launch():
    verify(); assert not (ROOT/'design/submission.json').exists()
    trial=[1,26,51,101]
    previous=[j for j in jobs() if j['stage']=='multistart' and j['ids']==trial]
    job=previous[-1]['job'] if previous else batch('multistart',trial)
    monitor=batch('monitor',mem=2,hours=24)
    write(ROOT/'design/submission.json',dict(trial=job,monitor=monitor,trial_ids=trial,automatic_full_release=True))
    print(read(ROOT/'design/submission.json'))
def jobs():
    return [json.loads(x) for x in (ROOT/'design/jobs.jsonl').read_text().splitlines()] if (ROOT/'design/jobs.jsonl').exists() else []
def query_jobs():
    jj=jobs();ids=[j['job'] for j in jj]
    live={}
    if not ids:return live,{}
    out=subprocess.check_output(['squeue','-h','-r','-j',','.join(ids),'-o','%i|%T'],text=True)
    for line in out.splitlines():
        a,b=line.split('|');live[a]=b
    out=subprocess.check_output(['sacct','-n','-X','-P','-j',','.join(ids),'-o','JobIDRaw,State,ExitCode,Elapsed,MaxRSS,ReqMem'],text=True)
    terminal={}
    for line in out.splitlines():
        a=line.split('|')
        if len(a)>=6:terminal[a[0]]=dict(state=a[1].split()[0].rstrip('+'),exit=a[2],elapsed=a[3],maxRSS=a[4],ReqMem=a[5])
    return live,terminal
def ensure(stage,ids,live,terminal):
    incomplete=[i for i in ids if not task_result(stage,i).exists()]
    if not incomplete:return True
    ledger=[j for j in jobs() if j['stage']==stage];fresh=[];recoveries=collections.defaultdict(list)
    for i in incomplete:
        attempts=[j for j in ledger if i in (j['ids'] or [])]
        if not attempts:fresh.append(i);continue
        last=attempts[-1];key=last['job']+'_'+str(i)
        if key in live:continue
        acct=terminal.get(key)
        if not acct:continue
        reason=TERMINAL_RESOURCE.get(acct['state'])
        if reason:
            mem=last['mem_GB']*2 if reason=='memory' else last['mem_GB']
            hours=last['hours']*2 if reason=='time' else last['hours']
            if mem>512 or hours>168:
                write(ROOT/'results/attention.json',dict(stage=stage,case=i,evidence=acct,reason='Requested recovery exceeds audited512GB/7day feasible budget'));continue
            recoveries[(mem,hours,reason)].append((i,key,acct))
        else:
            write(ROOT/'results/attention.json',dict(stage=stage,case=i,evidence=acct,reason='Non-resource terminal failure;no blind retry'))
    if fresh:batch(stage,fresh)
    for (mem,hours,reason),cases in recoveries.items():
        batch(stage,[r[0] for r in cases],mem=mem,hours=hours,recovery=dict(reason=reason,previous=[dict(case=i,job=key,evidence=a) for i,key,a in cases]))
    return False
def tick():
    verify()
    if (ROOT/'USER_STOPPED').exists():return 'stopped'
    if (ROOT/'results/completion.json').exists():return 'complete'
    live,terminal=query_jobs();trial=read(ROOT/'design/submission.json')['trial_ids']
    if not all(task_result('multistart',i).exists() for i in trial):
        ensure('multistart',trial,live,terminal);status='trial'
    else:
        assert all(read(task_result('multistart',i))['state']=='complete' for i in trial),'Trial code error'
        ids=[t['task_id'] for t in read(ROOT/'design/multistart_tasks.json')]
        if not ensure('multistart',ids,live,terminal):status='multistart'
        else:
            assert all(r['state']=='complete' for r in stage_results('multistart')),'Multistart code error'
            build_followup('refine');ids=[t['task_id'] for t in read(ROOT/'design/refine_tasks.json')]
            if not ensure('refine',ids,live,terminal):status='refine'
            else:
                assert all(r['state']=='complete' for r in stage_results('refine')),'Refinement code error'
                build_followup('profile');ids=[t['task_id'] for t in read(ROOT/'design/profile_tasks.json')]
                if not ensure('profile',ids,live,terminal):status='profile'
                else:report();status='complete'
    counts={s:len(stage_results(s)) if (ROOT/f'design/{s}_tasks.json').exists() else 0 for s in ['multistart','refine','profile']}
    write(ROOT/'results/status.json',dict(state=status,counts=counts,heartbeat=time.time(),live_tasks=len(live),production_changed=False))
    return status
def monitor():
    start=time.monotonic()
    while time.monotonic()-start<22*3600:
        with (ROOT/'design/controller.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            try:status=tick()
            except Exception as e:
                write(ROOT/'results/monitor_error.json',dict(error=repr(e),traceback=traceback.format_exc(),time=time.time()));raise
        if status in ['complete','stopped']:return
        time.sleep(30)
    batch('monitor',mem=2,hours=24,dependency=os.environ.get('SLURM_JOB_ID'))

def report():
    verify(); rr=stage_results('multistart')+stage_results('refine'); prof=stage_results('profile');rows=[];summary={}
    for r in rr+prof:
        row=dict(stage=r['stage'],task_id=r['task']['task_id'],model=r['model'],eligible=eligible(r),converged=r['optimizer_converged'],
            ll=r['fit_poisson_ll'],heldout_ll=r['heldout_poisson_ll'],dt_ll=r['dt_halving_ll_change'],
            fine_dt_ll=r['timestep_ll']['0.0025'],seconds=r['seconds'],fixed_middle_Ne=r['task'].get('fixed_middle_Ne'),**r['parameters'],**r['history'])
        rows.append(row)
    table(ROOT/'results/all_new_fits.tsv',rows)
    for model in ['two_epoch','three_epoch']:
        a=[r for r in rr if r['model']==model and eligible(r)];b=max(a,key=lambda r:r['fit_poisson_ll']);near=[r for r in a if b['fit_poisson_ll']-r['fit_poisson_ll']<=2]
        initial=[r for r in a if r['stage']=='multistart'];bestinitial=max(initial,key=lambda r:r['fit_poisson_ll'])
        summary[model]=dict(best=b,eligible_additional_starts=len(initial),new_starts_within_2_ll=sum(bestinitial['fit_poisson_ll']-r['fit_poisson_ll']<=2 for r in initial),
            all_retained_starts=sum(r['model']==model and r['stage']=='multistart' for r in rr),
            near_best_history_ranges={k:[min(r['history'][k] for r in near),max(r['history'][k] for r in near)] for k in b['history'] if b['history'][k] is not None},
            near_best_bound_fraction={k:sum(r['near_bound'][k] for r in near)/len(near) for k in NAMES[model]})
    b=summary['three_epoch']['best']; profile_rows=[]
    for fixed in read(ROOT/'design/contract.json')['profile_fixed_middle_Ne']:
        a=[r for r in prof if r['task']['fixed_middle_Ne']==fixed and eligible(r)]
        assert a,('No eligible physical-Ne profile point',fixed)
        p=max(a,key=lambda r:r['fit_poisson_ll'])
        profile_rows.append(dict(fixed_middle_Ne=fixed,ll=p['fit_poisson_ll'],delta_ll_from_unrestricted=b['fit_poisson_ll']-p['fit_poisson_ll'],
            heldout_ll=p['heldout_poisson_ll'],delta_heldout_ll_from_unrestricted=b['heldout_poisson_ll']-p['heldout_poisson_ll'],
            eligible_starts=len(a),dt_ll=p['dt_halving_ll_change'],**p['history'],**p['parameters'],task_id=p['task']['task_id']))
    table(ROOT/'results/profile_middle_Ne.tsv',profile_rows);write(ROOT/'results/optimization_summary.json',summary)
    write(ROOT/'results/profile_summary.json',dict(points=profile_rows,interpretation='Conditional composite-likelihood sensitivity;not confidence intervals;fixed physical middle-Ne and all nuisance parameters optimized within original bounds'))
    # Predicted folded SFS residuals for frozen production and current best candidates.
    train,held,meta=data();selected=read(ROOT/'inputs/selected_moments.json')['fit'];sfsrows=[]
    for label,r in [('frozen_production',selected),('audit_three_epoch',b),('audit_two_epoch',summary['two_epoch']['best'])]:
        expected=spectrum(r['model'],pars(r),train.sample_sizes)*r['theta_fit']
        if not expected.folded:expected=expected.fold()
        for k in np.flatnonzero(~np.ma.getmaskarray(train)):
            eh=float(expected[k])*meta['heldout_callable_bp']/meta['fit_callable_bp']
            sfsrows.append(dict(model=label,minor_allele_count=int(k),fit_observed=float(train[k]),fit_expected=float(expected[k]),
                heldout_observed=float(held[k]),heldout_expected=eh,fit_Pearson_residual=(float(train[k])-float(expected[k]))/np.sqrt(float(expected[k]))))
    table(ROOT/'results/SFS_residuals.tsv',sfsrows)
    done=dict(state='complete',additional_starts=150,refinements=15,profile_starts=80,original_inputs_unchanged=True,
              production_background_changed=False,other_jobs_changed=False,model_summary=summary,
              uncertainty='No bootstrap or confidence interval computed;composite-likelihood profiles do not account for linkage or genomic-background model inadequacy')
    write(ROOT/'results/completion.json',done)
    lines=['# Coastal ancestral single-population moments stability audit','',
        'Complete. The ongoing diPloSHIC background and all existing jobs remain unchanged.','',
        f"The frozen three-epoch fit has LL {selected['fit_poisson_ll']:.6f}; the best audit fit has LL {b['fit_poisson_ll']:.6f} and middle diploid Ne {b['history']['intermediate_Ne']:,.0f}.",
        f"Additional three-epoch starts recovering within 2 log-likelihood units: {summary['three_epoch']['new_starts_within_2_ll']}/{summary['three_epoch']['all_retained_starts']}. This is optimizer recovery, not demographic truth or uncertainty coverage.",'',
        '| Fixed middle diploid Ne | Δ composite lnL | Held-out lnL |','|---:|---:|---:|']
    lines += [f"| {r['fixed_middle_Ne']:,.0f} | {r['delta_ll_from_unrestricted']:.4f} | {r['heldout_ll']:.4f} |" for r in profile_rows]
    lines += ['', 'Profiles reoptimize root scale, recent size and both epoch durations, preserving the original bounds and ordering. They are conditional sensitivity summaries, not confidence intervals. Original data are a folded genomic-background SFS projected to 20 haploids from 23 diploids, with 16,900,819 callable fitting bases and 10,360,064 held-out bases. Mutation rate is fixed at 1.5e-8 and generation time at one year. Genomic backgrounds are not known neutral sites.','',
        'The original matched-neutral check passed its working π/SFS/LD thresholds but failed heterozygosity, FST and FIS. Neither a good SFS fit nor smaller-Ne sensitivity would establish that a single panmictic history is biologically adequate. Any changed background would require matched simulation validation and a separately labeled classifier sensitivity; this audit does not replace priors or reuse old simulations under a new label.','',
        'Methods follow the [moments native likelihood and optimization implementation](https://momentsld.github.io/moments/sfs/inference.html). Start counts and the physical-Ne grid are audit choices. The original model spectra, likelihoods and donor-input reconstruction passed independent checks in `design/prepared.json`.','',
        'Files: `results/all_new_fits.tsv`, `results/profile_middle_Ne.tsv`, `results/optimization_summary.json`, `results/SFS_residuals.tsv`, and `results/completion.json`.']
    (ROOT/'README.md').write_text('\n'.join(lines)+'\n')

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('mode',choices=['prepare','launch','worker','monitor','tick','report']);a.add_argument('stage',nargs='?');a.add_argument('index',nargs='?',type=int);v=a.parse_args()
    if v.mode=='worker':run_task(v.stage,v.index)
    else:globals()[v.mode]()
