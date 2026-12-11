"""Independent FSC rerun excluding one historical optimizer lineage from reuse.

No split-age region is forbidden. Independently rediscovered old solutions remain
eligible. Inference uses the unchanged, archived native FSC worker implementation.
"""
from pathlib import Path
import csv, fcntl, hashlib, importlib.util, json, math, os, shlex, shutil
import subprocess, sys, time, traceback
import numpy as np

R=Path(__file__).resolve().parents[1];B=R.parent
OLD=B/'fsc_north_corrected_fourfold_20261107'
PY=B/'tools/coast_demography_env/bin/python'
SELF=Path(__file__).resolve()
CONFIGS=['SI_N3','IM_N3','AM_N3','SC_N3']


def read(p):return json.loads(Path(p).read_text())
def write(p,z):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    q=p.with_name(p.name+f'.{os.getpid()}.tmp');q.write_text(json.dumps(z,indent=2,allow_nan=False)+'\n');q.replace(p)
def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for s in iter(lambda:f.read(4*1024*1024),b''):h.update(s)
    return h.hexdigest()
def seed(key):return 1+int(hashlib.sha256(('fsc_reoptimization_20261109_'+key).encode()).hexdigest()[:12],16)%999999
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
def stopped():return (R/'design/USER_STOPPED.json').exists()
def verify():
    for p,h in read(R/'design/source_hashes.json').items():assert digest(p)==h,('Frozen input/source changed',p)
    for p,h in read(R/'design/input_hashes.json').items():assert digest(p)==h,('Frozen FSC observations changed',p)
def array_expression(ids):
    values=sorted(set(ids));parts=[]
    if not values:return ''
    first=last=values[0]
    for i in values[1:]:
        if i==last+1:last=i;continue
        parts.append(str(first) if first==last else f'{first}-{last}');first=last=i
    parts.append(str(first) if first==last else f'{first}-{last}')
    return ','.join(parts)


def launch(indices,memory=4096,minutes=480,attempt=0,migration_override=False):
    assert not stopped(),'User stopped'
    if not indices:return
    resource=module('rerun_resource_policy',B/'scripts/20261106_resource_autorecovery.py')
    partition=resource.partition(memory/1024,minutes/60)
    for first in range(0,len(indices),500):
        ids=indices[first:first+500]
        wrap=f'cd {shlex.quote(str(B))}\nexec {shlex.quote(str(PY))} -I -B {shlex.quote(str(SELF))} worker "$SLURM_ARRAY_TASK_ID"'
        args=['sbatch','--parsable','--account=coughlan','--partition='+partition,'--requeue',
            '--cpus-per-task=30',f'--mem={memory}M',f'--time={minutes}',
            '--array='+array_expression(ids),'--job-name=fscR_worker',
            f'--output={R}/logs/worker_%A_%a.out',f'--error={R}/logs/worker_%A_%a.err',
            f'--export=ALL,FSC_ATTEMPT={attempt},OMP_NUM_THREADS=30,OMP_THREAD_LIMIT=30,OMP_WAIT_POLICY=PASSIVE,GOMP_SPINCOUNT=0,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1',
            '--wrap',wrap]
        job=subprocess.check_output(args,text=True).strip().split(';')[0]
        jobs=read(R/'design/jobs.json') if (R/'design/jobs.json').exists() else []
        jobs.append(dict(job=job,indices=ids,memory_mb=memory,minutes=minutes,attempt=attempt,
            submitted=time.time(),worker_cpus=30,FSC_batches=30))
        write(R/'design/jobs.json',jobs)
        print('Submitted',job,'cases',len(ids),flush=True)


def submit_monitor(after=None):
    existing=R/'design/monitor_submission.json'
    if existing.exists() and after is None:
        job=read(existing)['job']
        if subprocess.run(['squeue','-h','-j',job],capture_output=True,text=True).stdout.strip():return job
    args=['sbatch','--parsable','--account=prio_coughlan','--qos=prio_coughlan','--partition=priority',
        '--cpus-per-task=1','--mem=1024M','--time=23:00:00','--job-name=fscR_monitor',
        f'--output={R}/logs/monitor_%j.out',f'--error={R}/logs/monitor_%j.err',
        '--wrap',f'exec {PY} -I -B {SELF} monitor']
    if after:args.insert(-2,'--dependency=afterany:'+str(after))
    job=subprocess.check_output(args,text=True).strip().split(';')[0]
    write(existing,dict(job=job,submitted=time.time()));return job


def native():
    m=module('frozen_native_fsc',R/'software/native_workflow.py')
    m.ROOT=R;m.BASE=B;m.SELF=SELF;m.PY=PY;m.CONFIGS=CONFIGS
    m.seed=seed;m.launch=launch;m.submit_monitor=submit_monitor
    return m


def bootstrap_cases(m,fit):
    winner=fit['working_AIC_winner'];info=fit['models'][winner]
    # User requested bootstraps. These are explicitly conditional on this rerun
    # model/solution and do not certify global optimality or exclusion validity.
    write(R/'results/bootstrap_conditioning.json',dict(model=winner,
        optimization_recovery_flag=info['summary']['stable_likelihood_recovery'],
        original_optimizer_lineage_omitted_from_reuse=read(R/'design/exclusion.json'),
        independently_rediscovered_old_ages_eligible=True,
        conditional_not_model_averaged=True,user_requested_bootstraps_not_blocked_by_analyst_three_start_gate=True))
    data=np.load(R/'inputs/block_sfs.npz');indices=np.flatnonzero(data['roles']=='fit')
    out=R/'inputs/bootstrap';out.mkdir(exist_ok=True);draws=[];cases=[]
    for b in range(1,101):
        rng=np.random.default_rng(seed(f'bootstrap-draw-{b}'));ids=rng.choice(indices,len(indices),replace=True)
        fs=data['spectra'][ids].sum(0);m.obs(out/f'{b:04d}_MSFS.obs',fs)
        draws.append(dict(bootstrap=b,source_indices=ids.tolist(),block_ids=data['ids'][ids].tolist(),callable_sites=float(fs.sum())))
        for start in range(1,11):
            kw=dict(bootstrap=b,n=100000,loops=60)
            if start<=5:kw['init']=info['candidate_pvs'][start-1]
            cases.append(m.case(winner,'bootstrap',100*b+start,**kw))
    write(R/'design/bootstrap_draws.json',draws)
    return cases


def initial_split_for_diagnostics(result):
    if 'TSPLIT' in result['parameters']:return result['parameters']['TSPLIT']
    # FSC can emit a likelihood-only table while retaining the actual history
    # in its native maxL.par. Recover this diagnostic without changing the fit.
    events=[]
    for line in Path(result['par']).read_text().splitlines():
        fields=line.split()
        if len(fields)<8 or fields[-1]!='absoluteResize':continue
        try:values=list(map(float,fields[:5]))
        except ValueError:continue
        if values[1:4]==[1.,0.,1.]:events.append(values[0])
    assert len(events)==1 and events[0]>0,('Cannot recover native split',result['par'])
    return events[0]


def finish(m):
    fit=read(R/'results/original_fit_completion.json');winner=fit['working_AIC_winner']
    cases=read(R/'design/cases.json');rows=[];diagnostics=[]
    all_refined=m.completed(cases,'bootrefine',winner)
    all_scored=m.completed(cases,'bootscore',winner)
    all_initial=m.completed(cases,'bootstrap',winner)
    for b in range(1,101):
        refined=[q for q in all_refined if q['case']['bootstrap']==b]
        scored=[]
        for r in refined:
            q=[s for s in all_scored if s['case']['parent_key']==r['case']['key']]
            assert len(q)==3
            vals=[s['log10_likelihood'] for s in q]
            scored.append(dict(result=r,mean=float(np.mean(vals)),sd=float(np.std(vals,ddof=1))))
        scored.sort(key=lambda q:q['mean'],reverse=True);best=scored[0]
        rows.append(dict(bootstrap=b,config=winner,rescored_log10_likelihood=best['mean'],MC_SD_log10=best['sd'],**best['result']['parameters']))
        initial=[q for q in all_initial if q['case']['bootstrap']==b]
        diagnostics.append(dict(bootstrap=b,initial_starts=len(initial),refined_starts=len(refined),rescores_per_refined=3,
            best_minus_second_mean_log10=best['mean']-scored[1]['mean'],
            initial_split_min=min(initial_split_for_diagnostics(q) for q in initial),
            initial_split_max=max(initial_split_for_diagnostics(q) for q in initial),
            initial_likelihood_only_tables=sum('TSPLIT' not in q['parameters'] for q in initial),
            selected_split=best['result']['parameters']['TSPLIT'],
            competing_refined_split=scored[1]['result']['parameters']['TSPLIT']))
    m.tsv(R/'results/bootstrap_joint_estimates.tsv',rows);m.tsv(R/'results/bootstrap_optimizer_diagnostics.tsv',diagnostics)
    intervals=[];point=read(R/'results/models'/winner/'best_joint_MLE.json')
    for key in point:
        values=[q[key] for q in rows];lower,median,upper=np.quantile(values,[.025,.5,.975])
        z=dict(parameter=key,point_estimate=point[key],lower=float(lower),median=float(median),upper=float(upper),n_bootstrap=100,
            units='haploid gene copies' if key.startswith('N') else 'generations' if key.startswith('T') else 'forward probability into named target per generation')
        if key.startswith('N'):z.update(diploid_Ne_lower=float(lower/2),diploid_Ne_median=float(median/2),diploid_Ne_upper=float(upper/2))
        intervals.append(z)
    m.tsv(R/'results/bootstrap_conditional_intervals.tsv',intervals)
    done=dict(state='complete',time=time.time(),scope='user-requested optimizer-lineage-exclusion sensitivity',
        configurations=CONFIGS,point_starts=160,refinements=40,point_rescores=200,
        bootstrap_replicates=100,bootstrap_initial_starts=1000,bootstrap_refinements=200,bootstrap_rescores=600,
        working_AIC_winner=winner,point_split_generations=point['TSPLIT'],
        old_result_preserved=True,old_age_region_not_prohibited=True,
        optimization_recovery=fit['models'][winner]['summary']['stable_likelihood_recovery'],
        adequate_all_four_scalars=fit['models'][winner]['summary']['adequate_all_four_scalars'],
        intervals_conditional_on_model_and_mu=True,not_posterior=True)
    write(R/'results/completion.json',done);docs('Complete: fresh optimization, model comparison and100conditional block bootstraps')


def advance(m):
    cases=read(R/'design/cases.json')
    first=[c for c in cases if c['stage']=='start' and c['replicate']==1]
    if not all(m.status_path(c).exists() for c in first):return
    starts=[c for c in cases if c['stage']=='start']
    if len(starts)<160:
        tasks=read(R/'design/initial_tasks.json')
        m.ensure_new([m.case(t['config'],'start',t['replicate'],n=100000,loops=60,**({'init':t['init']} if t.get('init') else {})) for t in tasks if t['replicate']>1]);return
    m.summarize_initial();new=[]
    for config in CONFIGS:
        own=[c for c in cases if c['stage']=='start' and c['config']==config]
        if all(m.status_path(c).exists() for c in own) and not any(c['stage']=='refine' and c['config']==config for c in cases):
            ranked=sorted(m.completed(cases,'start',config),key=lambda q:q['parameters']['MaxEstLhood'],reverse=True)[:10]
            new += [m.case(config,'refine',i+1,n=1000000,loops=100,init=q['pv'],parent_key=q['case']['key']) for i,q in enumerate(ranked)]
        refs=[c for c in cases if c['stage']=='refine' and c['config']==config]
        if len(refs)==10 and all(m.status_path(c).exists() for c in refs) and not any(c['stage']=='score' and c['config']==config for c in cases):
            new += [m.case(config,'score',rank*10+j,n=5000000,par=read(m.status_path(c))['par'],parent_key=c['key']) for rank,c in enumerate(refs,1) for j in range(1,6)]
    if new:m.ensure_new(new);return
    scores=[c for c in cases if c['stage']=='score']
    if len(scores)!=200 or not all(m.status_path(c).exists() for c in scores):return
    if not (R/'results/original_fit_completion.json').exists():
        fit=m.evaluate_finalists();write(R/'results/exclusion_analysis_scope.json',dict(historical_point_excluded_from_reuse_only=True,
            no_age_bound_added=True,analysis_is_sensitivity_not_proof_historical_point_incorrect=True))
        docs('Fresh original-data comparison complete;100conditional physical-block bootstraps released')
        m.ensure_new(bootstrap_cases(m,fit));return
    boots=[c for c in cases if c['stage']=='bootstrap'];new=[]
    if not boots:return
    for b in range(1,101):
        own=[c for c in boots if c['bootstrap']==b]
        if all(m.status_path(c).exists() for c in own) and not any(c['stage']=='bootrefine' and c['bootstrap']==b for c in cases):
            ranked=sorted([read(m.status_path(c)) for c in own],key=lambda q:q['parameters']['MaxEstLhood'],reverse=True)[:2]
            new += [m.case(own[0]['config'],'bootrefine',b*10+j+1,n=1000000,loops=80,bootstrap=b,init=q['pv']) for j,q in enumerate(ranked)]
        refs=[c for c in cases if c['stage']=='bootrefine' and c['bootstrap']==b]
        if len(refs)==2 and all(m.status_path(c).exists() for c in refs) and not any(c['stage']=='bootscore' and c['bootstrap']==b for c in cases):
            new += [m.case(own[0]['config'],'bootscore',b*100+rank*10+j,n=2000000,bootstrap=b,par=read(m.status_path(c))['par'],parent_key=c['key']) for rank,c in enumerate(refs,1) for j in range(1,4)]
    if new:m.ensure_new(new);return
    scored=[c for c in cases if c['stage']=='bootscore']
    if len(scored)==600 and all(m.status_path(c).exists() for c in scored):finish(m)


def docs(state):
    marker='NORTH_FSC_REOPTIMIZATION_SENSITIVITY_20261109'
    text=f'''<!-- {marker} -->
## North FSC fresh optimization excluding the historical902k lineage from reuse,9November2026

{state}. Root `fsc_north_reoptimization_20261109/`. Userrequested omitting the single historical902264-generation fit from working selection and repeating optimization/modelcomparison/bootstraps. This is a separately labelled sensitivity analysis; historicaloriginalinputs/resultsarepreservedandnotdeclaredwrong. OldAM_N3refine0001anditsancestorstart0059areexcludedfromwarmseeds;thefulloriginalsplitrange1k..5mremainsfree,andindependentlyrediscoveredoldsolutionsareeligible.

LatestN3-onlypreference retained:SI/IM/AM/SC,3independentNelevelsand2changetimesperclade,2bidirectionalrateepochswithinactiveflow,independentNe/flowtimes. Exactsame257fourfoldblockSFS205fit/52heldout,18/28diploids,projected20x20,explicitinvariantmass,mu1.5e-8/gen1year,Ne100..1e7diploid,m1e-8..1e-3. NoN2refitsornewagecutoff.40freshstarts/model(5exactnonexcludedfinalistseeds,15jointlyperturbedseeds,20freshglobalstarts),top10/modelrefine1m/100ECM,each5x5m-genescoring. NativeFSCworker/likelihoodcodebyte-identicaltooriginal,c30/B30. OldscoresarenotmixedintonewMLEselection. ModelcomparisonreportscompositeAIC,heldoutSFS,residuals,scalaradequacy,boundsandrepeatedoptimumrecovery.

100original-fitting-physical-blockresamples;10FSCstarts/resample(5newcandidatewarm+5global),top2refine1m/80cycles,eachrefinedcandidate3x2mrescoringbeforeselectingjointbootstrapvector. Allresamplesretained. User-requestedconditionalbootstrapsproceedevenifanalyst's3-startflagremainsFalse;thatflagandpotentialmultipleagepeaksremainreported. Intervalsconditiononthismodel/optimizationanalysis/muandarenotmodelposteriororproof902kwasfalse. Nativearraysno%cap,30CPU/4GB/8hinitial,automaticmemory-only/time-only/preemptionrecovery,persistentprioritymonitor;codeerrorsheld. OtherFSC/moments/Relate/classifierresultsanduserstopsunchanged. Authoritativecompletionresults/completion.json.

Sources: [Excoffieretal2013](https://journals.plos.org/plosgenetics/article?id=10.1371/journal.pgen.1003905), [FSC2021](https://academic.oup.com/bioinformatics/article/37/24/4882/6308558). Originaloptimizer-lineageomissionisuser-requestedsensitivity,notpartofthepublisheddefaultpipeline. Fullcontract,seeds,excluded-sourcehashesandfixturesindesign/.
<!-- /{marker} -->
'''
    import re
    for p in [R/'README.md',B/'03_demographic_history_and_colonization.md',B/'22_pairwise_fsc_gene_flow_workflow.md',B/'20_current_chapter_results_summary.md']:
        s=p.read_text() if p.exists() else '';s=re.sub(r'<!-- '+marker+r' -->.*?<!-- /'+marker+r' -->\s*','',s,flags=re.S);p.write_text(text+'\n'+s)


def tick():
    verify()
    if stopped():return
    if (R/'results/completion.json').exists():write(R/'results/status.json',read(R/'results/completion.json'));return
    m=native();m.recover();advance(m)
    cases=read(R/'design/cases.json');counts={}
    for c in cases:
        q=counts.setdefault(c['stage'],dict(planned=0,complete=0));q['planned']+=1;q['complete']+=int(m.status_path(c).exists())
    write(R/'results/status.json',dict(state='running',time=time.time(),monitor=os.environ.get('SLURM_JOB_ID'),stages=counts,
        historical902k_optimizer_lineage_not_reused=True,split_age_bounds=[1000,5000000],Ne_epochs_per_clade=3))


def main():
    verify();mode=sys.argv[1]
    if stopped():return
    if mode=='worker':native().worker(int(sys.argv[2]))
    elif mode=='launch':
        assert read(R/'design/technical_fixtures.json')['passed'];m=native()
        tasks=read(R/'design/initial_tasks.json')
        m.ensure_new([m.case(t['config'],'start',1,n=100000,loops=60,init=t['init']) for t in tasks if t['replicate']==1])
        docs('Firstfourretainedoriginal-dataoptimizationssubmitted;remaining156releaseautomatically');print('Monitor',submit_monitor())
    elif mode=='tick':tick()
    elif mode=='monitor':
        with (R/'design/monitor.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);begun=time.monotonic()
            while time.monotonic()-begun<20*3600:
                if stopped() or (R/'results/completion.json').exists():return
                p=subprocess.run([str(PY),'-I','-B',str(SELF),'tick'],capture_output=True,text=True)
                if p.returncode:
                    with (R/'logs/monitor_errors.jsonl').open('a') as f:f.write(json.dumps(dict(time=time.time(),stderr=p.stderr[-6000:]))+'\n')
                time.sleep(45)
        submit_monitor(after=os.environ.get('SLURM_JOB_ID'))
    else:raise ValueError(mode)


if __name__=='__main__':main()
