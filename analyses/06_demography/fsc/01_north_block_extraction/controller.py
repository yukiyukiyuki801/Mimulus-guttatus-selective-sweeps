#!/usr/bin/env python3
"""Launch empirical inventory, construction checks and real neutral runtime draws.

This entry stage does not claim to have fitted an ABC-RF model. Full matched
multilocus reference size is decided after the measured-cost report.
"""
from pathlib import Path
import collections,csv,fcntl,hashlib,importlib.util,itertools,json,os,subprocess,sys,time,traceback
import numpy as np

B=Path(os.environ.get('CH4_BASE',Path.cwd())).resolve()
P=Path(__file__).resolve().parents[1]
SCRIPT=P/'software/controller.py'
SPY=B/'tools/slim_origin_env/bin/python';CPY=B/'tools/coast_demography_env/bin/python'
Q=100;SEED=2026110642;MODELS=['SI','IM','AM','SC']
VCF=B/'diversity_4fold_callable_no_maf_662_corrected/vcf/guttatus_662.fourfold.callable.no_maf.merged.vcf.gz'
SAMPLES=[B/'selection_scans/six_focal_groups/samples'/name for name in ['north_anc_node672.samples.txt','north_der_node968.samples.txt']]

def read(p):return json.loads(Path(p).read_text())
def write(p,x):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+f'.{os.getpid()}.tmp')
    t.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n');t.replace(p)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def table(p,rr):
    rr=list(rr);p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    if rr:
        with p.open('w') as f:
            w=csv.DictWriter(f,list(dict.fromkeys(k for r in rr for k in r)),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rr)
def obs():
    spec=importlib.util.spec_from_file_location('observables',P/'software/observables.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
def samples():return [p.read_text().split() for p in SAMPLES]
def verify():
    for p,h in read(P/'design/source_hashes.json').items():assert sha(p)==h,('Source changed',p)
    for row in read(P/'design/input_identity.json')['files']:
        st=Path(row['path']).stat();assert st.st_size==row['size'] and st.st_mtime_ns==row['mtime_ns'],row['path']
def docs(state):
    marker='NORTH_NEUTRAL_DEMOGRAPHY_LAUNCH_20261106'
    text=f'''<!-- {marker} -->
## North neutral SLiM demographic analysis started, 6 November 2026

User authorized starting the separate Q100 neutral demographic analysis. Exactly four models: SI, IM, AM and SC; three independently timed Ne epochs in each lineage; two asymmetric bidirectional migration-rate epochs within each active flow interval. No selection is simulated. Priors remain those in the plan below. Existing sweep, diPloSHIC and dating jobs are unchanged.

Root: `selection_scans/slim_north_demography_four_models_q100_20261106/`. Executable entry pipeline: `software/controller.py`; frozen sources, plan and input metadata under `design/`. The first stage extracts the real 18+28-sample fourfold data into physical 1Mb blocks, keeps explicit callable invariant positions and exact per-site missing diploids, projects and jointly folds 20x20 SFS, and inventories SNP pairs in each LD bin. Whole-block observed holdouts are frozen before extraction. No absent base is assumed invariant. Partially missing diploids are set wholly missing consistently in both sources. Source SNP/invariant overlaps at the same coordinate are resolved before callability filtering: a unique biallelic SNP record supersedes overlapping invariant records; identical duplicates count once; conflicting variant records, conflicting invariant-only records and non-biallelic coordinates are excluded and counted. Per-sample allele order is immaterial. This fixes observed duplicate-coordinate content without counting a base twice. Upstream VCF genotype/site filtering remains in force. Primary chromosomes and other indexed contigs are inventoried; eligibility requires at least 1,000 jointly callable fourfold records, without a SNP-count filter. This is a reproducible technical information floor, not a neutral-site definition. LD bins require at least30 estimable pairs in at least80% of fitting blocks; sparse bins remain reported and are not silently filled.

Actual small-SLiM fixtures check Ne/timing geometry, both recipient/source migration directions, AM/SC zero-flow intervals, sample identities, root-only recapitation, scaled times and mutation overlay, plus joint folding and compiled moments-LD estimator parity. Full empirical LD calculations use the same frozen summaries as simulations. The estimators are the installed moments1.6.1 compiled genotype-count functions, not a new phased-LD estimator; its pinned adapter avoids unnecessary VCF/HDF5 conversion. All 15 two-population D2/Dz/pi2 moments and separate within-population dosage-r2 curves are retained. The 5% pooled minor-allele filter applies to LD only; descriptive within-clade r2 additionally requires within-clade MAF5%. TajimaD_projected uses the projected segregating-site expectation and is labelled as such.

Twelve fixed, independent prior draws (three/model) measure actual 1Mb-block cost over the broad prior; they are runtime draws, not 12 genome-wide ABC references or an empirical model fit. They use one representative fitting block's real fourfold spacing/missingness. Forward simulations have zero mutations; standard root recapitation supplies unrecorded ancestral history and neutral mutations are overlaid after restoring biological time. No10Ne forward burn, selected-allele survival/fixation gate, or success-only redraw. Source and output hashes bind each draw. Cost report extrapolates to the actual complete fitting-block count and initial4,000multilocus dataset proposal before committing that reference size. Slow draws are retained with technical timeout flags and automatic same-draw resource recovery; they cannot be replaced by faster parameters.

State: **{state}**. Authoritative submission, status and audit files: `design/submission.json`, `results/status.json`, `results/entry_audit.json`. A large reference library, trained demographic classifier and empirical migration/split estimates are not yet claimed. This entry stage automatically assembles inventory, computes empirical LD, runs measured-cost simulations and writes the report; a later reference release must use that report, not treat a one-block simulation as a genome-wide dataset.

Methods follow the already verified [Roux et al. demographic model-comparison design](https://doi.org/10.1371/journal.pbio.2000234), with project-specific SLiM/Q100/size epochs/ABC-RF adaptations. [pyslim recapitation](https://tskit.dev/pyslim/docs/latest/tutorial.html) and [moments unphased LD parsing](https://momentsld.github.io/moments/ld/parsing.html) document the components used here.
<!-- /{marker} -->

'''
    for name in ['03_demographic_history_and_colonization.md','20_current_chapter_results_summary.md']:
        path=B/name
        with path.open('r+') as f:
            fcntl.flock(f,fcntl.LOCK_EX);s=f.read();a='<!-- '+marker+' -->';z='<!-- /'+marker+' -->'
            if a in s:
                before,tail=s.split(a,1);_,after=tail.split(z,1);s=before+text+after
            else:s=text+s
            f.seek(0);f.write(s);f.truncate()
    write(P/'results/status.json',dict(state=state,updated=time.time(),selection=False))

def draw(index):
    model=MODELS[(index-1)//3];rng=np.random.default_rng(SEED+index*1009)
    logU=lambda lo,hi:float(np.exp(rng.uniform(np.log(lo),np.log(hi))))
    ticks=round(logU(1000,1000000)/Q);split=ticks*Q
    changes=[]
    for lineage in range(2):
        while True:
            ages=sorted([round(logU(100,split)/Q),round(logU(100,split)/Q)])
            if 0<ages[0]<ages[1]<ticks:break
        changes.append(sorted([ticks-x for x in ages]))
    durations=[];migration=[]
    if model!='SI':
        k=2 if model=='IM' else 3
        # Dirichlet over physical durations followed by deterministic largest-remainder rounding.
        raw=rng.dirichlet(np.ones(k))*(ticks-k);base=np.floor(raw).astype(int)
        for j in np.argsort(-(raw-base))[:ticks-k-int(base.sum())]:base[j]+=1
        durations=(base+1).tolist();rates=np.array([[logU(1e-8,1e-3),logU(1e-8,1e-3)] for _ in range(2)])
        flow=rates.tolist()
        if model=='AM':flow+=[[0.,0.]]
        elif model=='SC':flow=[[0.,0.]]+flow
        start=0
        for duration,rate in zip(durations,flow):
            migration.append(dict(start_tick=start,end_tick=start+duration,m_A_to_D=rate[0],m_D_to_A=rate[1]));start+=duration
    sizes=[[logU(3000,1e7) for _ in range(3)] for _ in range(2)]
    r=float(-4e-8*np.log(1-rng.uniform()*(1-np.exp(-2))))
    return dict(index=index,model=model,seed=400000000+index*100003,Q=Q,root_Ne=logU(1e4,1e7),
        split_generations=split,Ne_A=sizes[0],Ne_D=sizes[1],Ne_change_forward_ticks=changes,
        migration_intervals=migration,migration_duration_ticks=durations,mu=1.5e-8,r=r)

def event_parameters(c,L):
    ticks=int(c['split_generations']//Q);assert ticks>=3
    changes=c['Ne_change_forward_ticks'];times={0,ticks}
    for x in changes:times.update(x)
    for x in c['migration_intervals']:times.update([x['start_tick'],x['end_tick']])
    rows=[]
    for t in sorted(times):
        # A boundary at sampling has no fictitious extra epoch.
        if t==ticks:continue
        sizes=[round(c[key][np.searchsorted(changes[j],t,side='right')]/Q) for j,key in enumerate(['Ne_A','Ne_D'])]
        flow=[0.,0.]
        for e in c['migration_intervals']:
            if e['start_tick']<=t<e['end_tick']:flow=[e['m_A_to_D'],e['m_D_to_A']]
        rows.append(dict(tick=3+t,N_A=sizes[0],N_D=sizes[1],m_A_to_D=flow[0]*Q,m_D_to_A=flow[1]*Q))
    assert rows[-1]['N_A']>=18 and rows[-1]['N_D']>=28
    return dict(NROOT=round(c['root_Ne']/Q),LENGTH=L,R=c['r']*Q,END_TICK=2+ticks,
        SAMPLE_A=18,SAMPLE_D=28,EVENT_TICKS=[x['tick'] for x in rows],
        N_A=[x['N_A'] for x in rows],N_D=[x['N_D'] for x in rows],
        M_A_TO_D=[x['m_A_to_D'] for x in rows],M_D_TO_A=[x['m_D_to_A'] for x in rows]),rows

def prepare():
    from cyvcf2 import VCF as Reader
    if (P/'design/prepared.json').exists():verify();return
    for name in ['software/jobs','inputs/blocks','runs','results','logs']:(P/name).mkdir(parents=True,exist_ok=True)
    a,d=samples();assert len(a)==18 and len(d)==28 and len(set(a+d))==46
    v=Reader(str(VCF));assert set(a+d)<=set(v.samples)
    contigs=list(zip(v.seqnames,v.seqlens));v.close()
    assert all(n>0 for c,n in contigs)
    shards=[[dict(chrom=c,length=n)] for c,n in contigs if c.startswith('Chr_')]
    other=[dict(chrom=c,length=n) for c,n in contigs if not c.startswith('Chr_')]
    if other:shards.append(other)
    blocks=[]
    for c,n in contigs:
        for lo in range(0,n,1000000):
            blocks.append(dict(id=len(blocks)+1,chrom=c,start0=lo,end0=min(lo+1000000,n)))
    rng=np.random.default_rng(SEED);held=set(rng.permutation(len(blocks))[:round(len(blocks)*.2)].tolist())
    for j,b in enumerate(blocks):b['role']='heldout' if j in held else 'fit'
    write(P/'design/shards.json',shards);write(P/'design/blocks.json',blocks)
    write(P/'design/runtime_draws.json',[draw(i) for i in range(1,13)])
    table(P/'inputs/samples.tsv',[dict(sample=s,pop=pop) for pop,ss in [('A',a),('D',d)] for s in ss])
    write(P/'design/input_identity.json',dict(files=[dict(path=str(p),size=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns) for p in [VCF,Path(str(VCF)+'.csi'),*SAMPLES]],samples=[a,d],indexed_contigs=len(contigs)))
    write(P/'design/execution_contract.json',dict(authorized=True,stage='data/implementation/runtime entry',selection=False,Q=100,
        size_epochs=3,migration_active_epochs=2,migration_bidirectional=True,models=MODELS,
        observed_holdout='Fixed20percentphysicalblockIDsbeforedataextraction',minimum_callable_records=1000,
        minimum_LD_pairs=30,minimum_fit_block_coverage=.8,
        runtime_draws=12,reference_datasets_released=0,full_reference_provisional=4000,
        data_unit='One parameter draw plus the complete matched multiblock observation panel',
        raw_VCF_fingerprint='size/mtime/indexsha;fullmultigigabytehashnotrepeatedperworker',
        no_within_clade_structure=True,no_selected_sites=True,no_artificial_concurrency_cap=True,
        resource_recovery='Same draw/seed,recordalltechnicalattempts;workersrequeueonScavenge',
        LD_adapter='moments1.6.1compiled3x3genotypecounts;paritybeforeapplication'))
    bound=list((P/'software').glob('*.py'))+list((P/'software').glob('*.slim'))+list((P/'design').glob('*.json'))+SAMPLES
    bound+=[Path(str(VCF)+'.csi')]
    write(P/'design/source_hashes.json',{str(p):sha(p) for p in bound if p.name!='source_hashes.json'})
    write(P/'design/prepared.json',dict(state='complete',shards=len(shards),physical_blocks=len(blocks)))

def extract(index):
    from cyvcf2 import VCF as Reader
    verify();a,d=samples();v=Reader(str(VCF),samples=a+d);order=[v.samples.index(s) for s in a+d]
    m=obs();started=time.time();shard=read(P/'design/shards.json')[index-1];allblocks=read(P/'design/blocks.json');report=[]
    for contig in shard:
        blocks=[b for b in allblocks if b['chrom']==contig['chrom']];current=0;pp=[];gg=[];seen=collections.Counter()
        def flush(b):
            out=P/f'inputs/blocks/block_{b["id"]:04d}';out.mkdir(exist_ok=True)
            pos=np.asarray(pp,dtype=np.int32);g=np.asarray(gg,dtype=np.int8).reshape(-1,46,2)
            np.savez_compressed(out/'observation.npz',positions=pos,genotypes=g,missing_diploids=(g<0).any(2))
            if len(g):
                ss,values=m.summarize(pos,g,False);np.savez_compressed(out/'summaries.npz',**values)
            else:ss=dict(callable_sites=0)
            row=dict(b,**ss,eligible=len(g)>=1000,filters=dict(seen))
            write(out/'inventory.json',row);report.append(row)
        for coordinate,group in itertools.groupby(v(contig['chrom']),key=lambda rec:rec.POS):
            x=coordinate-1;records=list(group)
            while current<len(blocks) and x>=blocks[current]['end0']:
                flush(blocks[current]);current+=1;pp.clear();gg.clear();seen.clear()
            if current==len(blocks):raise ValueError('Coordinate outside header')
            seen['records']+=len(records);seen['unique_coordinates']+=1
            g,reason=resolve_coordinate(records,order)
            seen[reason]+=1
            if g is None:continue
            g,keep=m.ascertain(g[None,:,:]);g=g[0]
            if not keep[0]:seen['callability_failed']+=1;continue
            assert (g<=1).all();pp.append(x-blocks[current]['start0']);gg.append(g.copy());seen['kept']+=1
            if seen['unique_coordinates']%50000==0:write(P/f'results/extract_{index:02d}_progress.json',dict(contig=contig['chrom'],position=coordinate,seconds=time.time()-started))
        while current<len(blocks):flush(blocks[current]);current+=1;pp.clear();gg.clear();seen.clear()
    v.close();write(P/f'results/extract_{index:02d}.json',dict(state='complete',blocks=report,seconds=time.time()-started))

def resolve_coordinate(records,order):
    """Deterministic variant precedence; never double-count an all-sites base."""
    variants={};invariants={}
    for r in records:
        if r.REF not in 'ACGT' or len(r.REF)!=1 or len(r.ALT)>1 or any(t not in 'ACGT' or len(t)!=1 for t in r.ALT):
            return None,'excluded_non_biallelic_coordinate'
        g=np.asarray(r.genotypes,dtype=np.int8)[order,:2].copy();g[(g<0).any(1)]=-1;g.sort(axis=1)
        assert (g<=1).all()
        (variants if r.ALT else invariants)[(r.REF,tuple(r.ALT),g.tobytes())]=g
    chosen=variants if variants else invariants
    if len(chosen)!=1:return None,'excluded_conflicting_variants' if variants else 'excluded_conflicting_invariants'
    if variants and invariants:reason='variant_precedes_invariant'
    elif len(records)>1:reason='identical_duplicates_collapsed'
    else:reason='unique_record'
    return next(iter(chosen.values())),reason

def assembly():
    verify();rr=[]
    for i in range(1,len(read(P/'design/shards.json'))+1):rr+=read(P/f'results/extract_{i:02d}.json')['blocks']
    eligible=[b for b in rr if b['eligible']];fit=[b for b in eligible if b['role']=='fit'];held=[b for b in eligible if b['role']=='heldout']
    assert len(fit)>=20 and len(held)>=5,('Insufficientneutraldata',len(fit),len(held))
    write(P/'inputs/eligible_blocks.json',eligible);table(P/'results/block_inventory.tsv',[{k:v for k,v in b.items() if k!='filters'} for b in rr])
    # Fixed data-information floor only, not conditioning on demographic fitting.
    counts=np.array([np.load(P/f'inputs/blocks/block_{b["id"]:04d}/summaries.npz')['ld_pair_counts'] for b in fit])
    bins=(counts>=30).mean(0)>=.8
    write(P/'inputs/LD_bin_availability.json',dict(edges=obs().EDGES.tolist(),fit_coverage=(counts>=30).mean(0).tolist(),use=bins.tolist(),threshold_pairs=30,threshold_block_fraction=.8))
    representative=sorted(fit,key=lambda x:x['callable_sites'])[len(fit)//2]
    write(P/'inputs/runtime_representative_block.json',representative)
    write(P/'results/data_inventory.json',dict(state='complete',all_physical_blocks=len(rr),eligible=len(eligible),fit=len(fit),heldout=len(held),fit_callable=sum(b['callable_sites'] for b in fit),heldout_callable=sum(b['callable_sites'] for b in held),LD_bins_retained=int(bins.sum()),runtime_block=representative['id']))
    doc=read(P/'design/plan.json');doc['status']='STARTED_DATA_AND_RUNTIME_AUDIT';doc['no_jobs_submitted']=False;doc['inference']['actual_empirical_block_count_not_yet_audited']=False
    # Keep frozen plan intact; record current execution state in its own file.
    write(P/'design/execution_state.json',doc)
    docs('Empirical inventory assembled; full LD and twelve real neutral runtime draws continue automatically.')
    return eligible

def ld_worker(index):
    verify();b=next(x for x in read(P/'inputs/eligible_blocks.json') if x['id']==index);out=P/f'inputs/blocks/block_{index:04d}';z=np.load(out/'observation.npz')
    if (out/'LD_complete.json').exists():return
    started=time.time();scalar,values=obs().summarize(z['positions'],z['genotypes'],True)
    np.savez_compressed(out/'full_summaries.npz',**values);write(out/'LD_complete.json',dict(state='complete',seconds=time.time()-started,scalar=scalar))

def run_forward(c,L,out,seconds=82800):
    out.mkdir(parents=True,exist_ok=True);p,events=event_parameters(c,L)
    write(out/'applied_parameters.json',dict(draw=c,SLiM=p,events=events));cmd=[str(B/'tools/slim_origin_env/bin/slim'),'-s',str(c['seed'])]
    for key,value in dict(p,OUT=str(out)).items():
        val=('c('+','.join(map(str,value))+')') if isinstance(value,list) else json.dumps(value)
        cmd+=['-d',key+'='+val]
    cmd+=[str(P/'software/kernel.slim')];write(out/'command.json',dict(argv=cmd))
    t=time.time()
    with (out/'stdout').open('w') as f,(out/'stderr').open('w') as e:
        r=subprocess.run(cmd,stdout=f,stderr=e,timeout=seconds)
    if r.returncode:raise RuntimeError((out/'stderr').read_text()[-3000:])
    assert (out/'termination.txt').read_text().strip()=='complete'
    with (out/'events.tsv').open() as f:actual=list(csv.DictReader(f,delimiter='\t'))
    assert len(actual)==len(events)
    for x,y in zip(actual,events):
        for k,v in y.items():assert np.isclose(float(x[k]),v,rtol=1e-5,atol=1e-12),(k,x,y)
    return dict(forward_seconds=time.time()-t,events=events)

def complete_ancestry(c,out):
    import tskit,pyslim,msprime
    ts=tskit.load(out/'forward.trees');pedigrees=np.loadtxt(out/'sample_pedigrees.tsv',dtype=np.int64,ndmin=1)
    found={x.metadata.get('pedigree_id'):x.id for x in ts.individuals() if x.metadata}
    ids=[found[int(x)] for x in pedigrees];assert len(ids)==46 and len(set(ids))==46
    assert all(ts.individual(i).population==1 for i in ids[:18])
    assert all(ts.individual(i).population==2 for i in ids[18:])
    nodes=[n for i in ids for n in ts.individual(i).nodes]
    ts=ts.simplify(nodes,keep_input_roots=True,filter_populations=False)
    # Both contemporary populations descend from the recorded p1 root founders.
    # Recapitation must extend those root lineages only, without post-split flow.
    root_pops={ts.node(n).population for tr in ts.trees() for n in tr.roots}
    assert root_pops=={1},('Unexpected recapitation roots',root_pops)
    start=time.time();ts=pyslim.recapitate(ts,ancestral_Ne=c['root_Ne']/Q,recombination_rate=c['r']*Q,
        random_seed=c['seed']+1,model=msprime.StandardCoalescent())
    assert all(tr.num_roots==1 for tr in ts.trees())
    tab=ts.dump_tables();tab.nodes.time*=Q;tab.mutations.time*=Q;tab.migrations.time*=Q;tab.time_units='generations';ts=tab.tree_sequence()
    ts=msprime.sim_mutations(ts,rate=c['mu'],model=msprime.BinaryMutationModel(),keep=False,random_seed=c['seed']+2,discrete_genome=True)
    ts.dump(out/'observed_ancestry.trees')
    return ts,dict(recapitation_and_overlay_seconds=time.time()-start,trees=ts.num_trees,sites=ts.num_sites,sample_haplotypes=ts.num_samples,root_populations_before_recap=sorted(root_pops),biological_time=True)

def observe_simulation(ts,b,out):
    z=np.load(P/f'inputs/blocks/block_{b["id"]:04d}/observation.npz');positions=z['positions'];missing=z['missing_diploids'];g=np.zeros((len(positions),46,2),dtype=np.int8)
    # Overlay only the actual physical fourfold coordinates, including invariants.
    index={int(p):i for i,p in enumerate(positions)}
    for v in ts.variants():
        k=index.get(int(v.site.position))
        if k is not None:g[k]=v.genotypes.reshape(46,2)
    g[missing]=-1;m=obs();g,keep=m.ascertain(g);assert keep.all()
    np.savez_compressed(out/'observation.npz',positions=positions,genotypes=g)
    scalar,values=m.summarize(positions,g,False);np.savez_compressed(out/'summaries.npz',**values);return scalar

def benchmark(index):
    verify();assert read(P/'results/fixtures.json')['state']=='complete'
    c=read(P/'design/runtime_draws.json')[index-1];b=read(P/'inputs/runtime_representative_block.json');out=P/f'runs/runtime_{index:02d}';out.mkdir(exist_ok=True)
    if (out/'completion.json').exists():return
    start=time.time();f=run_forward(c,b['end0']-b['start0'],out,int(os.environ.get('NDEM_SECONDS','82800')))
    ts,r=complete_ancestry(c,out);scalar=observe_simulation(ts,b,out)
    write(out/'completion.json',dict(state='complete',draw=c,block=b,**f,**r,scalar=scalar,total_seconds=time.time()-start,
        tree_sha256=sha(out/'observed_ancestry.trees'),observation_sha256=sha(out/'observation.npz')))

def fixtures():
    verify();m=obs();from moments.LD import Parsing
    import moments
    rng=np.random.default_rng(SEED)
    g=rng.binomial(1,.35,size=(50,46,2)).astype(np.int8);g[3,1]=-1;G=m.dosage(g)
    left,right=np.triu_indices(len(g),1);cs=m.genotype_counts(G,left,right)
    for gi,cols in enumerate([slice(0,18),slice(18,46)]):
        d2,dz,pi2,d=Parsing.compute_pairwise_stats(G[:,cols],genotypes=True)
        for key,expected in [('DD_'+str(gi)+'_'+str(gi),d2),('Dz_'+('_'.join([str(gi)]*3)),dz),('pi2_'+('_'.join([str(gi)]*4)),pi2)]:
            np.testing.assert_allclose(Parsing._call_sgc(key,cs,True),expected,rtol=1e-10,atol=1e-12)
    fs,fold=m.sfs(g);np.testing.assert_allclose(fold,moments.Spectrum(fs,mask_corners=False).fold().data)
    report=[]
    for i,model in enumerate(MODELS):
        c=draw(i*3+1);c.update(root_Ne=10000.,split_generations=2000,Ne_A=[6000.,5000.,4000.],Ne_D=[8000.,7000.,6000.],Ne_change_forward_ticks=[[5,14],[7,16]],r=1e-9)
        rates=[[.001,.0001],[.0002,.0008]]
        intervals={'SI':[], 'IM':[(0,10,*rates[0]),(10,20,*rates[1])],
            'AM':[(0,5,*rates[0]),(5,12,*rates[1]),(12,20,0.,0.)],
            'SC':[(0,8,0.,0.),(8,13,*rates[0]),(13,20,*rates[1])]}[model]
        c['migration_intervals']=[dict(start_tick=a,end_tick=b,m_A_to_D=x,m_D_to_A=y) for a,b,x,y in intervals]
        out=P/f'design/fixtures/{model}';f=run_forward(c,50000,out,180);ts,r=complete_ancestry(c,out)
        assert ts.num_samples==92 and ts.num_sites>0
        report.append(dict(model=model,**f,**r))
    for c in read(P/'design/runtime_draws.json'):
        p,rr=event_parameters(c,1000000)
        assert all(0<=x['m_A_to_D']<=.1 and 0<=x['m_D_to_A']<=.1 for x in rr)
        assert all(x<y for x,y in zip(p['EVENT_TICKS'],p['EVENT_TICKS'][1:]))
    write(P/'results/fixtures.json',dict(state='complete',actual_SLIM=report,LD_compiled_estimator_parity=True,joint_folding_parity=True,selection=False))

def submit(mode,ids=None,deps=None,attempt=0):
    worker=mode in ['extract','ld','benchmark'];base_mem=12 if mode in ['benchmark','ld'] else 4
    mem=min(384,base_mem*2**attempt);hours=23 if mode=='benchmark' else 12 if mode in ['extract','ld'] else 1
    if mode=='benchmark':hours=min(336,23*2**attempt)
    python=SPY if mode=='benchmark' else CPY
    partition='day,ycga,scavenge' if hours<=23 and worker else 'week' if hours>24 else 'day,ycga'
    path=P/f'software/jobs/{mode}_{time.time_ns()}.sbatch'
    path.write_text(f'''#!/bin/bash
#SBATCH --job-name=ndem100_{mode}
#SBATCH --partition={partition}
#SBATCH --cpus-per-task=1
#SBATCH --mem={mem}G
#SBATCH --time={hours:02d}:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
set -euo pipefail
cd {B}
export CH4_BASE={B} OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_MAX_THREADS=1 NDEM_SECONDS={max(60,hours*3600-300)} PYTHONDONTWRITEBYTECODE=1
{python} -I -B {SCRIPT} {mode} '''+('"$SLURM_ARRAY_TASK_ID"' if ids else '')+'\n')
    args=['sbatch','--parsable','--output='+str(P/'logs/%x_%A_%a.out'),'--error='+str(P/'logs/%x_%A_%a.err')]
    if ids:args+=['--array='+','.join(map(str,ids))]
    if deps:args+=['--dependency=afterany:'+':'.join(map(str,deps))]
    job=subprocess.check_output(args+[str(path)],text=True).strip().split(';')[0]
    return dict(mode=mode,job=job,ids=ids,attempt=attempt,mem_GB=mem,hours=hours,submitted=time.time())

def launch():
    verify();marker=P/'design/submission.json'
    if marker.exists():print(read(marker));return
    n=len(read(P/'design/shards.json'));jobs=[submit('extract',list(range(1,n+1))),submit('fixtures')]
    jobs.append(submit('advance',deps=[x['job'] for x in jobs]));write(marker,jobs)
    docs('STARTED: empirical fourfold extraction and actual four-model construction checks submitted; automatic cost audit follows.')
    print(json.dumps(jobs))

def incomplete(mode,ids):
    if mode=='extract':return [i for i in ids if not (P/f'results/extract_{i:02d}.json').exists()]
    if mode=='fixtures':return [] if (P/'results/fixtures.json').exists() else [1]
    if mode=='benchmark':return [i for i in ids if not (P/f'runs/runtime_{i:02d}/completion.json').exists()]
    return [i for i in ids if not (P/f'inputs/blocks/block_{i:04d}/LD_complete.json').exists()]

def recover(mode,ids,stage):
    missing=incomplete(mode,ids)
    if not missing:return None
    write(P/'results/resource_recovery_wait.json',dict(enabled=True,mode=mode,ids=missing,time=time.time(),reason='Persistentresource-monitorownsclassifiedsame-caseretries'))
    return False


def advance():
    verify()
    with (P/'design/advance.lock').open('a') as f:
        fcntl.flock(f,fcntl.LOCK_EX)
        fixes=[]
        for mode,ids in [('extract',list(range(1,len(read(P/'design/shards.json'))+1))),('fixtures',[1])]:
            x=recover(mode,ids,'entry')
            if x is False:return
            if x:fixes.append(x)
        if fixes:
            cb=submit('advance',deps=[x['job'] for x in fixes]);write(P/f'design/entry_recovery_{time.time_ns()}.json',fixes+[cb]);return
        eligible=assembly();jobs=[submit('ld',[x['id'] for x in eligible]),submit('benchmark',list(range(1,13)))]
        jobs.append(submit('collect',deps=[x['job'] for x in jobs]));write(P/'design/runtime_submission.json',jobs)

def collect():
    verify();eligible=read(P/'inputs/eligible_blocks.json');fixes=[]
    for mode,ids in [('ld',[x['id'] for x in eligible]),('benchmark',list(range(1,13)))]:
        x=recover(mode,ids,'cost')
        if x is False:return
        if x:fixes.append(x)
    if fixes:
        cb=submit('collect',deps=[x['job'] for x in fixes]);write(P/f'design/cost_recovery_{time.time_ns()}.json',fixes+[cb]);return
    rr=[read(P/f'runs/runtime_{i:02d}/completion.json') for i in range(1,13)];fit=[x for x in eligible if x['role']=='fit']
    table(P/'results/runtime.tsv',[dict(index=x['draw']['index'],model=x['draw']['model'],split_generations=x['draw']['split_generations'],max_Ne=max(x['draw']['Ne_A']+x['draw']['Ne_D']),seconds=x['total_seconds'],forward=x['forward_seconds'],recap=x['recapitation_and_overlay_seconds']) for x in rr])
    times=np.array([x['total_seconds'] for x in rr]);report=dict(state='entry_complete',data=read(P/'results/data_inventory.json'),fixtures='passed',runtime_draws=12,
        one_block_seconds_quantiles=np.quantile(times,[0,.5,.9,1]).tolist(),fitting_blocks=len(fit),
        estimated_4000_multilocus_CPU_hours=float(times.mean()*len(fit)*4000/3600),
        estimate_excludes_full_LD_and_queue=True,
        cost_warning='Twelvebroad-priordrawsarenotanaccurateruntimedistribution;showextremesandcensoredattemptsaswell',
        full_reference_released=False,needs_next='UsemeasuredcostandLDavailabilitytofinalizereferenceexecution;do_not_substitute_one_block_for_multilocusdataset')
    write(P/'results/entry_audit.json',report);docs('Entry checks and empirical summaries COMPLETE; measured multilocus cost available in entry_audit.json. Large reference not released by this entry controller.')

if __name__=='__main__':
    mode=sys.argv[1]
    try:
        if mode in ['extract','ld','benchmark']:globals()[{'ld':'ld_worker'}.get(mode,mode)](int(sys.argv[2]))
        else:globals()[mode]()
    except Exception as e:
        write(P/f'results/error_{mode}_{os.environ.get("SLURM_ARRAY_TASK_ID","main")}_{time.time_ns()}.json',dict(error=repr(e),traceback=traceback.format_exc(),mode=mode,when=time.time(),technical_failure=True))
        raise
