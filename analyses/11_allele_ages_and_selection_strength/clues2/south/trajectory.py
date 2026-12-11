"""Native CLUES2 fixed-MLE trajectories; exact time-column streaming only.

No likelihood optimization, allele editing, new demographic model, or tree sampling.
The native 3-D tree mixture is replaced by its exact streaming log-add-exp sum.
"""
from pathlib import Path
import argparse,csv,gzip,hashlib,importlib.util,json,os,sys,time
import numpy as np
from scipy.special import logsumexp
from scipy.stats import norm
ROOT=Path(__file__).resolve().parents[1]
B=ROOT.parents[1]
PARENT=ROOT
sys.path.insert(0,str(B/'tools/CLUES2'))
spec=importlib.util.spec_from_file_location('native_clues_io',PARENT/'software/inference_io_diagnostics.py')
native=importlib.util.module_from_spec(spec);spec.loader.exec_module(native)

def read(p):return json.loads(Path(p).read_text())
def write(p,x):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_name(p.name+f'.{os.getpid()}.tmp');tmp.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n');tmp.replace(p)
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save_npz(p,**kw):
    p=Path(p);tmp=p.with_name(p.name+f'.{os.getpid()}.tmp')
    with tmp.open('wb') as f:np.savez_compressed(f,**kw)
    tmp.replace(p)

def setup(case,horizon=50000,df=450,boundary=20000):
    assert digest(case['source_fit'])==case['source_fit_sha256'],'Frozen selection fit changed'
    exact=read(case['source_fit'])['optimizer']['selection']
    assert case['selection']==exact,'Trajectory must use full-precision fitted selection'
    prep=read(case['source_preparation'])
    for key in ('times','coal'):
        assert digest(prep[key])==prep[key+'_sha256'],('Input changed',key)
    args=argparse.Namespace(times=prep['times'],coal=prep['coal'],N=None,
        popFreq=prep['pop_frequency'],tCutoff=horizon,df=df,h=.5,
        timeBins=[boundary] if case['preferred_model']=='two_epoch' else None,
        ancientSamps=None,ancientHaps=None)
    tb,t,epochs,N,f,ag,ah,nc,cf,lf,l1,ds,ans,h=native.load_data(args)
    N*=.5
    lin=np.linspace(0,1,2000);lin[0]=1e-10;lin[-1]=1-1e-10
    z=norm.ppf(lin);cdf=norm.cdf(z)
    sel=np.r_[np.array(case['selection']),0.][np.digitize(epochs,tb,right=False)-1]
    return dict(tb=tb,t=t,epochs=epochs,N=N,f=f,ag=ag,ah=ah,nc=int(nc),cf=cf,
                lf=lf,l1=l1,ds=ds,ans=ans,h=h,z=z,cdf=cdf,sel=sel)

def backward(d,i,sel):
    tran=native._nstep_log_trans_prob(d['N'][0],sel[0],d['f'],d['z'],d['cdf'],d['cdf'],d['h'])
    pre=int(len(np.unique(d['N']))+len(np.unique(sel))==2)
    return native.backward_algorithm(sel,d['t'][:,:,i],d['ds'],d['ans'],d['epochs'],d['N'],d['h'],
        d['f'],d['lf'],d['l1'],d['z'],d['cdf'],d['cdf'],d['ag'],d['ah'],tran,
        noCoals=d['nc'],precomputematrixboolean=pre,currFreq=d['cf'])

def forward(d,i):
    return native.forward_algorithm(d['sel'],d['t'][:,:,i],d['ds'],d['ans'],d['epochs'],d['N'],d['h'],
        d['f'],d['lf'],d['l1'],d['z'],d['cdf'],d['cdf'],d['ag'],d['ah'],noCoals=d['nc'])

def stream(d,cols,checkpoint=None,identity='',progress=None):
    M=d['t'].shape[2];assert M>1, 'Production uses matching 20-tree importance panels'
    mix=np.full((len(d['f']),len(cols)),-np.inf);weights=np.full(M,np.nan);lrs=np.full(M,np.nan);start=0
    if checkpoint and Path(checkpoint).exists():
        with np.load(checkpoint,allow_pickle=False) as q:
            assert str(q['identity'])==identity,'Checkpoint identity mismatch'
            start=int(q['next_tree']);mix=q['mix'];weights=q['weights'];lrs=q['lrs']
    zero=np.zeros(len(d['epochs']))
    for i in range(start,M):
        beta=backward(d,i,zero);weights[i]=logsumexp(beta[-2]);del beta
        beta=backward(d,i,d['sel']);alpha=forward(d,i)
        lrs[i]=logsumexp(beta[-2])-weights[i]
        mix=np.logaddexp(mix,lrs[i]+(alpha[cols+1,:]+beta[cols,:]).T)
        del alpha,beta
        assert np.isfinite(lrs[i]) and np.isfinite(weights[i]),'Nonfinite tree likelihood'
        if checkpoint:save_npz(checkpoint,identity=identity,next_tree=i+1,mix=mix,weights=weights,lrs=lrs)
        if progress:write(progress,dict(next_tree=i+1,total_trees=M,heartbeat=time.time()))
    post=np.exp(mix-logsumexp(mix,axis=0))
    assert np.isfinite(post).all() and np.max(abs(post.sum(axis=0)-1))<1e-10
    return post,weights,lrs

def run(i):
    import fcntl
    assert not (ROOT/'design/USER_STOPPED.json').exists(),'User stopped'
    c=read(ROOT/'design/trajectory_cases.json')[i-1]
    out=ROOT/'runs'/f'trajectory_{i:04d}';out.mkdir(parents=True,exist_ok=True)
    with (out/'writer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if (out/'completion.json').exists():return
        for p,h in read(ROOT/'design/source_hashes.json').items():assert digest(p)==h,('Source changed',p)
        start=time.time();d=setup(c)
        # Native posterior column0 is AFTER one backward update: generation1.
        generations=np.unique(np.r_[np.arange(1,11),np.arange(50,50000,50),49999]).astype(int)
        identity=hashlib.sha256(json.dumps(c,sort_keys=True).encode()).hexdigest()
        post,weights,lrs=stream(d,generations-1,out/'checkpoint.npz',identity,out/'progress.json')
        lr=float(logsumexp(lrs)-np.log(len(lrs)))
        error=abs(lr-c['parent_logLR'])
        assert error<=5.1e-5,('Frozen native logLR mismatch',lr,c['parent_logLR'],error)
        cdf=np.cumsum(post,axis=0);means=d['f']@post
        quant={k:d['f'][np.minimum((cdf<q).sum(axis=0),len(d['f'])-1)] for k,q in [('lower95',.025),('median',.5),('upper95',.975)]}
        flags=list(c['preferred_fit_flags'])
        if abs(means[0]-d['cf'])>.05:flags.append('near_present_mean_differs_from_conditioning_frequency_gt_0.05')
        output=out/'frequency_summaries.tsv.gz'
        with gzip.open(output,'wt') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['generations_ago','mean','median','lower95','upper95','point_type'])
            # The observed conditioning point has NO fabricated posterior interval.
            w.writerow([0,d['cf'],'','','','observed_conditioning_frequency'])
            for j,t in enumerate(generations):w.writerow([int(t),float(means[j]),*[float(quant[k][j]) for k in ('median','lower95','upper95')],'conditional_inferred'])
        save_npz(out/'frequency_posterior_snapshots.npz',generations_ago=generations,frequencies=d['f'],probability=post,
            exact_selection=np.array(c['selection']),neutral_weights=weights,tree_logLR=lrs)
        write(out/'completion.json',dict(state='complete',case_id=i,marker_id=c['marker_id'],preferred_model=c['preferred_model'],
            exact_selection=c['selection'],native_logLR=lr,parent_rounded_logLR=c['parent_logLR'],logLR_parity_error=error,
            observed_present_frequency=d['cf'],nearest_grid_frequency=float(d['f'][np.argmin(abs(d['f']-d['cf']))]),
            inferred_generation1_mean=float(means[0]),frequency_conditioning_preserved=True,time1_is_not_present=True,
            flags=flags,seconds=time.time()-start,tree_count=int(d['t'].shape[2]),trajectory_points=len(generations),
            conditional_on_fixed_MLE=True,selection_uncertainty_integrated=False,source_preparation=c['source_preparation'],
            source_fit=c['source_fit'],summary=str(output),summary_sha256=digest(output),
            snapshots=str(out/'frequency_posterior_snapshots.npz')))

def fixtures():
    import ast,io
    # All loaded statistical functions must match the native author implementation.
    orig=ast.parse((B/'tools/CLUES2/inference.py').read_text())
    adapted=ast.parse((PARENT/'software/inference_io_diagnostics.py').read_text())
    funcs=lambda a:{x.name:ast.dump(x,include_attributes=False) for x in a.body if isinstance(x,ast.FunctionDef)}
    aa,bb=funcs(orig),funcs(adapted)
    assert {k for k in aa if aa[k]!=bb[k]}=={'load_times'}
    cc=read(ROOT/'design/trajectory_cases.json');first=next((c for c in cc if c['preferred_model']=='constant'),dict(cc[0],preferred_model='constant',selection=[cc[0]['selection'][0]]));two=next((c for c in cc if c['preferred_model']=='two_epoch'),dict(first,preferred_model='two_epoch',selection=[first['selection'][0],first['selection'][0]]))
    checks=[]
    for c in (first,two):
        d=setup(c,horizon=200,df=70,boundary=100);cols=np.array([0,1,49,99,149,198])
        post,weights,lrs=stream(d,cols)
        native.epochs=d['epochs']
        ref=native.traj_wrapper(c['selection'],d['tb'],d['N'],d['h'],d['f'],d['t'],d['lf'],d['l1'],d['z'],d['cdf'],d['cdf'],
            d['ag'],d['ah'],d['epochs'],d['nc'],d['cf'],.1,d['ds'],d['ans'],weights)
        delta=float(np.max(abs(post-np.exp(ref[:,cols]))));assert delta<1e-10,delta
        ll=-native.likelihood_wrapper(c['selection'],d['tb'],d['N'],d['h'],d['f'],d['t'],d['lf'],d['l1'],d['z'],d['cdf'],d['cdf'],
            d['ag'],d['ah'],d['epochs'],d['nc'],d['cf'],.1,d['ds'],d['ans'],io.StringIO(),weights)
        assert abs(ll-(logsumexp(lrs)-np.log(len(lrs))))<1e-10
        checks.append(dict(model=c['preferred_model'],fixture_horizon=200,fixture_df=70,posterior_max_abs_error=delta,likelihood_error=float(abs(ll-(logsumexp(lrs)-np.log(len(lrs)))))))
    # Exact checkpoint replay and output parity on the same fixture.
    cp=ROOT/'design/fixture_checkpoint.npz'
    got,ww,ll=stream(d,cols,cp,'fixture');again,_,_=stream(d,cols,cp,'fixture')
    assert np.array_equal(got,again);cp.unlink()
    # Time-index check: with no genealogy emissions, beta row0 equals a single
    # backward transition initialized at the closest observed-frequency grid bin.
    d['epochs']=np.arange(5.);d['N']=np.full(5,10000.);d['sel']=np.zeros(5);d['t']=np.zeros((2,0,2));d['ds']=d['ans']=np.array([]);d['nc']=1
    tran=native._nstep_log_trans_prob(10000.,0.,d['f'],d['z'],d['cdf'],d['cdf'],.5)
    beta=backward(d,0,d['sel']);expected=tran[np.argmin(abs(d['f']-d['cf'])),:]
    delta=float(np.max(abs(np.exp(beta[0]-logsumexp(beta[0]))-np.exp(expected-logsumexp(expected)))))
    assert delta<1e-10,('Time index fixture',delta)
    write(ROOT/'design/native_parity_checks.json',dict(passed=True,streaming=checks,checkpoint_exact_replay=True,
        time1_single_backward_transition_error=delta,posterior_column0_generation=1,native_function_AST_identical_except_legacy_input_parser=True,
        technical_fixtures_not_additional_biological_fits=True,time=time.time()))

if __name__=='__main__':
    if sys.argv[1]=='fixtures':fixtures()
    else:run(int(sys.argv[1]))
