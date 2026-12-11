"""New independent partial-sweep histories with source-native founder labels."""
from pathlib import Path
import hashlib,json,os,sqlite3,subprocess,tempfile,time,math,shutil
import numpy as np
import pandas as pd
import resource_helpers as H

def cohort(name):return next(c for c in H.read(H.ROOT/'design/cohorts.json') if c['name']==name)

def deterministic_seed(*parts):
    return int.from_bytes(hashlib.sha256('|'.join(map(str,parts)).encode()).digest()[:8],'big')%(2**31-2)+1

def Ne(c,age):
    if c['kind']=='mimulus_baseline':
        return next(e['Ne'] for e in reversed(c['history']['backward_epochs']) if age>=e['age_generations'])
    return c['Nref']

def draw(c,truth,role,rep,attempt):
    seed=deterministic_seed('HaploSweep_paper20261122',c['name'],truth,role,rep,attempt)
    rng=np.random.default_rng(seed);N=c['Nref']
    if c['kind']=='mimulus_baseline':
        mu=float(rng.uniform(*c['mu_uniform']))
        while True:
            r=float(rng.exponential(c['r_exponential_scale']))
            if r<=c['r_upper']:break
        s=float(np.exp(rng.uniform(*np.log(c['s_log_uniform']))));alpha=2*N*s
    else:mu=c['mu'];r=c['r'];alpha=float(rng.uniform(*c['selection_alpha_uniform']));s=alpha/(2*N)
    onset=float(rng.uniform(*c['onset_uniform']))
    if truth=='HARD':
        f0=1/(2*Ne(c,onset)) if c['kind']=='mimulus_baseline' else float(rng.uniform(*c['hard_f0_uniform']))
    elif truth=='SOFT':f0=float(rng.uniform(*c['soft_f0_uniform']))
    else:f0=None
    return dict(seed=seed,mu=mu,r=r,s=s,alpha=alpha,onset=onset,f0=f0)

def demographic_args(c):
    N=c['Nref']
    if c['kind']=='paper_human':
        g=H.read(H.ROOT/'design/Gravel_model.json');p={'YRI':0,'CEU':1,'CHB':2}[c['population']]
        n=[0,0,0];n[p]=c['n'];t=g['T_EU_AS_generations']/(4*N)
        eu=g['N_EU0']*math.exp(g['growth_EU']*g['T_EU_AS_generations'])
        asia=g['N_AS0']*math.exp(g['growth_AS']*g['T_EU_AS_generations'])
        ma=np.array([[0,g['m_AF_EU'],g['m_AF_AS']],[g['m_AF_EU'],0,g['m_EU_AS']],
                     [g['m_AF_AS'],g['m_EU_AS'],0]])*4*N
        q=['-I','3',*map(str,n),'-n','1',str(g['N_AF']/N),'-n','2',str(eu/N),'-n','3',str(asia/N),
           '-g','2',str(4*N*g['growth_EU']),'-g','3',str(4*N*g['growth_AS']),'-ma']
        q+=['x' if i==j else str(ma[i,j]) for i in range(3) for j in range(3)]
        q+=['-ej',str(t),'3','2','-eg',str(t),'2','0','-en',str(t),'2',str(g['N_B']/N),
             '-em',str(t),'1','2',str(4*N*g['m_AF_B']),'-em',str(t),'2','1',str(4*N*g['m_AF_B']),
             '-ej',str(g['T_OOA_generations']/(4*N)),'2','1',
             '-en',str(g['T_AF_generations']/(4*N)),'1',str(g['N_A']/N)]
        return q
    if c['kind']=='mimulus_baseline':
        q=[]
        for e in c['history']['backward_epochs']:
            if e['age_generations']==0:q+=['-eN','0',str(e['Ne']/N)]
            else:q+=['-eN',str(e['age_generations']/(4*N)),str(e['Ne']/N)]
        return q
    return []

def command(c,truth,d,forward_only=False):
    tool=H.read(H.ROOT/'design/tools.json');N=c['Nref'];L=c['L']
    mem_mb=int(os.environ.get('SLURM_MEM_PER_NODE','6144'));heap=max(512,int(mem_mb*.6))
    q=[tool['java'],f'-Xmx{heap}m','-XX:ActiveProcessorCount=1','-XX:ParallelGCThreads=1',
       '-cp',str(H.ROOT/'software/java_classes')+os.pathsep+tool['msms'],'at.MSLike',
       '-N',str(N),'-ms',str(c['n']),'1','-t',str(4*N*d['mu']*L),
       '-r',str(4*N*d['r']*L),str(L),*demographic_args(c)]
    if truth!='NEUTRAL':
        q+=['-SAA',str(d['alpha']),'-SaA',str(d['alpha']/2),'-Saa','0','-Sp','.5','-Smu','0','-Snu','0']
        if c['kind']=='paper_human':
            f=[d['f0']]*3
            if d['onset']>=920:f[2]=0.
            q+=['-SI',str(d['onset']/(4*N)),'3',*map(str,f)]
        else:q+=['-SI',str(d['onset']/(4*N)),'1',str(d['f0'])]
        q+=['-Smark','-oTrace']
        if not forward_only:q+=['-oOC','-oCL','at.mabs.stats.HaploSweepFounderAudit']
    if forward_only:q+=['-NC']
    q+=['-threads','1','-seed',str(d['seed']),'-oFP','0.0000000000000']
    return q

class NativeGenerationZeroError(RuntimeError):
    """A verified zero-generation msms failure, distinct from biological rejection."""


def zero_generation_failure(cmd, errors):
    if '-SI' not in cmd:
        return False
    time_arg=float(cmd[cmd.index('-SI')+1])
    nref=float(cmd[cmd.index('-N')+1])
    if math.floor(time_arg*4*nref+0.5)!=0:
        return False
    return ('java.lang.NullPointerException' in errors and
            (('because "selectionData" is null' in errors and 'CoalescentEventCalculator.nextCoalescentSelection' in errors)
             or ('because "restartCondition" is null' in errors and 'DefaultSelectionSimulator.forwardSimulator' in errors)))


def execute(cmd,directory,name):
    stdout=directory/(name+'.txt');stderr=directory/(name+'.err')
    start=time.monotonic()
    with stdout.open('w') as out,stderr.open('w') as err:
        result=subprocess.run(cmd,stdout=out,stderr=err,
                              timeout=int(os.environ.get('CH4_NATIVE_SECONDS','13000')))
    errors=stderr.read_text()
    if 'OutOfMemoryError' in errors:raise MemoryError(errors[-1500:])
    if zero_generation_failure(cmd,errors):
        raise NativeGenerationZeroError(errors[-3000:])
    if 'Exception in thread' in errors:
        raise RuntimeError(f"Native msms thread failed at seed {cmd[cmd.index('-seed')+1]}: {errors[-3000:]}")
    if result.returncode:raise RuntimeError(f'Native simulator failed {result.returncode}: {errors[-1500:]}')
    return stdout,time.monotonic()-start

def endpoint(text,c):
    p={'YRI':0,'CEU':1,'CHB':2}[c['population']] if c['kind']=='paper_human' else 0
    k=3 if c['kind']=='paper_human' else 1
    final=None;latest=None
    for line in text.splitlines():
        z=line.split()
        if len(z)!=1+2*k:continue
        try:a=np.array([float(v) for v in z])
        except ValueError:continue
        if latest is None or a[0]<latest[0]:latest=a
        if abs(a[0])<1e-12:final=float(a[2+2*p])
    if final is None and latest is not None:
        # msms terminates its forward trace at global absorption. With no
        # forward/reverse selected mutation, that endpoint remains absorbed.
        active=latest[2::2]
        if k==3 and latest[0]*4*c['Nref']>=920:active=active[:2]
        if np.all(active==0.):final=0.
        elif np.all(active==1.):final=1.
    if final is None:raise RuntimeError('No sampling-time or globally absorbed frequency in native trace')
    return final

def parse(path,n,truth):
    lines=path.read_text().splitlines();j=next(i for i,s in enumerate(lines) if s.startswith('segsites:'))
    S=int(lines[j].split(':')[1]);origin=next((int(s.split(':')[1]) for s in lines if s.startswith('OriginCount:')),None)
    if not S:return np.empty(0),np.empty((0,n),np.int8),None,origin
    positions=np.array([float(v) for v in lines[j+1].split()[1:]])
    seq=lines[j+2:j+2+n];assert len(positions)==S and len(seq)==n and all(len(s)==S for s in seq)
    a=np.frombuffer(''.join(seq).encode(),np.uint8).reshape(n,S).T.copy()
    selected=None
    if truth!='NEUTRAL':
        ix=np.flatnonzero(positions==.5);assert len(ix)==1,('Missing/duplicate selected marker',ix)
        selected=int(ix[0]);assert origin is not None
        founder_lines=[s for s in lines if s.startswith('FOCAL_FOUNDER_COUNT:')]
        assert len(founder_lines)==1,'Missing sampled founder audit'
        origin=int(founder_lines[0].split(':')[1])
        labels=np.array([int(v) for s in lines if s.startswith('FOCAL_FOUNDER_IDS:') for v in s.split(':')[1].split(',')])
        assert len(labels)==n and np.array_equal(labels>0,a[selected]!=48)
        assert len(set(labels[labels>0]))==origin
        assert np.all(np.isin(np.delete(a,selected,axis=0),[48,49]))
        # msms marks distinct selected founder lineages with 1..9,a..z,*.
        # Every nonzero character at this ONE marker is a derived carrier.
        a[selected]=(a[selected]!=48).astype(np.uint8)+48
    else:assert np.isin(a,[48,49]).all()
    return positions,(a-48).astype(np.int8),selected,origin

def score(c,positions,hap,selected,directory,full=False):
    n=c['n'];L=c['L'];ac=hap.sum(1);eligible=(ac/n>=.05)&(ac/n<=.95)&(ac>=2)&(n-ac>=2)
    if selected is None:
        indices=np.flatnonzero(eligible)
        selected=int(indices[np.argmin(abs(positions[indices]-.5))]) if len(indices) else None
    if selected is None:return dict(scorable=False,reason='no_MAF_eligible_neutral_core'),pd.DataFrame()
    key='v'+str(selected);index=int(selected);radius=c['radius']
    base=dict(core_id=key,core_frequency=float(ac[index]/n),SNPs=len(positions),selected=selected,
              physical_position=float(positions[index]*L),radius=radius)
    if not eligible[index] or index<radius or len(positions)-1-index<radius:
        return dict(base,scorable=False,reason='MAF_or_cluster_flanks'),pd.DataFrame()
    bp=np.floor(positions*L).astype(np.int64)+1
    with (directory/'input.hap').open('wb') as out:
        for row in np.ascontiguousarray(hap.T,dtype=np.uint8):out.write((row+48).tobytes()+b'\n')
    with (directory/'input.map').open('w') as out:
        for j,p,b in zip(range(len(positions)),positions,bp):out.write(f'1\tv{j}\t{p*L*1.25e-6:.15g}\t{b}\n' if c['kind'].startswith('paper') else f'1\tv{j}\t{p*L*4e-6:.15g}\t{b}\n')
    dest=directory/'scores.tsv.gz';tools=H.read(H.ROOT/'design/tools.json')
    start=int(bp[index]);end=start
    if full:start=int(L/2-25000)+1;end=int(L/2+25000)
    cmd=[tools['haplosweep'],'calc','-i',str(directory/'input.hap'),'-m',str(directory/'input.map'),
         '-w',str(radius),'-e',str(c['extension']),'-maf','.05','-cutoff','.05','-gap-scale','20000',
         '-max-gap','200000','-trunc-ok','0','-trunc','.5','-t','1','-region',f'{start}-{end}','-o1',str(dest)]
    _,seconds=execute(cmd,directory,'haplosweep')
    log=(directory/'haplosweep.txt').read_text()
    if 'finished!' not in log or not dest.exists():raise RuntimeError('HaploSweep incomplete output: '+log[-1000:])
    z=pd.read_csv(dest,sep='\t');x=z[z['#locusID']==key]
    if not len(x):return dict(base,scorable=False,reason='native_EHH_edge_gap_or_cluster_failure',score_seconds=seconds),z
    assert len(x)==1
    r=x.iloc[0].to_dict()
    values={k:float(r[k]) if np.isfinite(float(r[k])) else None
            for k in ["'1'_freq",'iHH1','iHH0','iHHL1','iHHL0','uiHS','uRiHS1','uRiHS0','uiHSL']}
    finite=values['uiHSL'] is not None and all(values[k] is not None and values[k]>0 for k in ['iHH1','iHH0','iHHL1','iHHL0'])
    return dict(base,scorable=finite,reason='' if finite else 'zero_rounded_integral_or_undefined_raw_iHSL',
                score_seconds=seconds,**values),z

class LocalCheckpointDatabase:
    """Only local SQLite locking/journals; shared snapshots are ordinary files.

    Persist every accepted case and at least once per 60s during rejections.
    A resource interruption replays unsaved rejection attempts at identical seeds.
    """
    def __init__(self,path):
        self.shared=Path(path)
        self.temp=tempfile.TemporaryDirectory(prefix='HaploSweep_DB_',dir=os.environ.get('SLURM_TMPDIR','/tmp'))
        self.local=Path(self.temp.name)/'cases.sqlite'
        if self.shared.exists():
            shutil.copyfile(self.shared,self.local)
            journal=Path(str(self.shared)+'-journal')
            if journal.exists():shutil.copyfile(journal,Path(str(self.local)+'-journal'))
        self.con=sqlite3.connect(self.local,timeout=120)
        self.con.execute('PRAGMA journal_mode=DELETE');self.con.execute('PRAGMA synchronous=FULL')
        assert self.con.execute('PRAGMA quick_check').fetchall()==[('ok',)]
        self.dirty=False;self.accepted_dirty=False;self.last_snapshot=time.monotonic()
    def execute(self,sql,*args):
        start=sql.lstrip().split()[0].upper()
        if start in ['INSERT','UPDATE','DELETE','CREATE']:
            self.dirty=True
            if 'accepted' in sql:self.accepted_dirty=True
        return self.con.execute(sql,*args)
    def commit(self):
        self.con.commit()
        if self.dirty and (self.accepted_dirty or not self.shared.exists() or time.monotonic()-self.last_snapshot>=60):self.snapshot()
    def snapshot(self):
        checkpoint=Path(self.temp.name)/'snapshot.sqlite'
        target=sqlite3.connect(checkpoint);self.con.backup(target);target.close()
        pending=self.shared.with_name(self.shared.name+'.'+str(os.getpid())+'.snapshot')
        with checkpoint.open('rb') as source,pending.open('wb') as dest:
            shutil.copyfileobj(source,dest);dest.flush();os.fsync(dest.fileno())
        journal=Path(str(self.shared)+'-journal')
        if journal.exists():
            # Preserve the original legacy pair; never expose its hot journal
            # next to a newly replaced clean snapshot.
            legacy=self.shared.with_name('legacy_shared_checkpoint.sqlite')
            if not legacy.exists():shutil.copyfile(self.shared,legacy)
            journal.rename(Path(str(legacy)+'-journal'))
        pending.replace(self.shared)
        self.dirty=False;self.accepted_dirty=False;self.last_snapshot=time.monotonic()
    def close(self):
        self.con.commit()
        if self.dirty:self.snapshot()
        self.con.close();self.temp.cleanup()

def database(path):
    con=LocalCheckpointDatabase(path)
    con.execute('CREATE TABLE IF NOT EXISTS attempts(rep INTEGER,attempt INTEGER,state TEXT,data TEXT,PRIMARY KEY(rep,attempt))')
    con.execute('CREATE TABLE IF NOT EXISTS accepted(rep INTEGER PRIMARY KEY,data TEXT)');con.commit();return con


def audit_existing(con,c,spec,out):
    # Preserve all completed payloads. Only cases lacking the sampled-lineage
    # observer are regenerated at the SAME draw/seed to audit their truth label.
    con.execute('CREATE TABLE IF NOT EXISTS founder_audit(rep INTEGER PRIMARY KEY, old_data TEXT, new_data TEXT, action TEXT)')
    for rep,raw in con.execute('SELECT rep,data FROM accepted ORDER BY rep').fetchall():
        data=json.loads(raw);d=data['parameters']
        if spec['truth']=='NEUTRAL' or d.get('founder_rule')=='represented_sampled_carriers_v1':continue
        with tempfile.TemporaryDirectory(prefix='HaploSweep_founder_audit_',dir=os.environ.get('SLURM_TMPDIR','/tmp')) as temp:
            work=Path(temp);path,_=execute(command(c,spec['truth'],d),work,'genetic')
            pos,hp,selected,founders=parse(path,c['n'],spec['truth'])
            assert float(hp[selected].mean())==d['sample_selected_frequency']
            native=next(int(s.split(':')[1]) for s in path.read_text().splitlines() if s.startswith('OriginCount:'))
            assert native==d['founders']
            corrected=dict(data);corrected['parameters']=dict(d,founders=founders,native_origin_count=native,founder_rule='represented_sampled_carriers_v1')
            valid=(founders==1 if spec['truth']=='HARD' else founders>=2)
            con.execute('INSERT INTO founder_audit VALUES(?,?,?,?)',(rep,raw,json.dumps(corrected,allow_nan=False),'retain' if valid else 'sampled_founder_filter_rejection'))
            if valid:
                con.execute('UPDATE accepted SET data=? WHERE rep=?',(json.dumps(corrected,allow_nan=False),rep))
                con.execute('UPDATE attempts SET data=? WHERE rep=? AND attempt=?',(json.dumps(corrected['parameters'],allow_nan=False),rep,data['attempt']))
            else:
                con.execute('DELETE FROM accepted WHERE rep=?',(rep,))
                con.execute('UPDATE attempts SET state=?,data=? WHERE rep=? AND attempt=?',('sampled_founder_filter_rejection',json.dumps(corrected['parameters'],allow_nan=False),rep,data['attempt']))
            con.commit()


def batch(stage,i):
    H.verify();spec=(H.read(H.ROOT/'design/probes.json') if stage=='probe' else H.cases())[i-1]
    c=cohort(spec['cohort']);out=H.directory(stage,i);con=database(out/'cases.sqlite')
    audit_existing(con,c,spec,out)
    for rep in range(spec['first'],spec['first']+spec['count']):
        if con.execute('SELECT 1 FROM accepted WHERE rep=?',(rep,)).fetchone():continue
        row=con.execute('SELECT MAX(attempt) FROM attempts WHERE rep=?',(rep,)).fetchone()
        attempt=(row[0]+1) if row[0] is not None else 0
        while True:
            d=draw(c,spec['truth'],spec['role'],rep,attempt)
            with tempfile.TemporaryDirectory(prefix='HaploSweep_paper_',dir=os.environ.get('SLURM_TMPDIR','/tmp')) as temp:
                work=Path(temp);t=time.monotonic();ef=None
                try:
                    if spec['truth']!='NEUTRAL':
                        f,ps=execute(command(c,spec['truth'],d,True),work,'forward')
                        ef=endpoint(f.read_text(),c)
                        if ef in [0.,1.]:
                            state='endpoint_absorbed';record=dict(d,endpoint=ef,seconds=ps)
                            con.execute('INSERT INTO attempts VALUES(?,?,?,?)',(rep,attempt,state,json.dumps(record,allow_nan=False)));con.commit()
                            attempt+=1;continue
                    path,gs=execute(command(c,spec['truth'],d),work,'genetic')
                except NativeGenerationZeroError as exc:
                    record=dict(d,native_onset_generation=0,technical_reason=str(exc),seconds=time.monotonic()-t)
                    con.execute('INSERT INTO attempts VALUES(?,?,?,?)',(rep,attempt,'technical_unavailable_generation_zero',json.dumps(record)))
                    con.commit()
                    attempt+=1
                    continue
                pos,hp,selected,founders=parse(path,c['n'],spec['truth'])
                if spec['truth']!='NEUTRAL':
                    # Same RNG seed; coalescent completion may move the trace's
                    # iterator but cannot change its sampling-time endpoint.
                    assert math.isclose(endpoint(path.read_text(),c),ef,rel_tol=0,abs_tol=1e-12)
                    f=float(hp[selected].mean())
                    state='accepted'
                    if f<.05 or f>.95:state='sample_frequency_outside_paper_range'
                    elif spec['truth']=='HARD' and founders!=1:state='hard_multiple_founders'
                    elif spec['truth']=='SOFT' and founders<2:state='soft_single_founder'
                else:f=None;state='accepted'
                native_origins=next((int(s.split(':')[1]) for s in path.read_text().splitlines() if s.startswith('OriginCount:')),None)
                record=dict(d,endpoint=ef,sample_selected_frequency=f,founders=founders,native_origin_count=native_origins,
                            founder_rule='represented_sampled_carriers_v1',genetic_seconds=gs,seconds=time.monotonic()-t)
                if state!='accepted':
                    con.execute('INSERT INTO attempts VALUES(?,?,?,?)',(rep,attempt,state,json.dumps(record,allow_nan=False)));con.commit()
                    attempt+=1;continue
                result,all_scores=score(c,pos,hp,selected,work)
                data=dict(cohort=c['name'],truth=spec['truth'],role=spec['role'],rep=rep,attempt=attempt,
                          parameters=record,score=result,accepted_under_published_biological_filter=True)
                con.execute('INSERT INTO attempts VALUES(?,?,?,?)',(rep,attempt,'accepted',json.dumps(record,allow_nan=False)))
                con.execute('INSERT INTO accepted VALUES(?,?)',(rep,json.dumps(data,allow_nan=False)));con.commit()
                break
    counts=dict(con.execute('SELECT state,COUNT(*) FROM attempts GROUP BY state').fetchall())
    n=con.execute('SELECT COUNT(*) FROM accepted').fetchone()[0];assert n==spec['count']
    con.close();H.write(out/'completion.json',dict(state='complete',**spec,accepted=n,attempt_states=counts,
        independent_selected_SNP_replicates=True,no_empirical_predictions=True))
