#!/usr/bin/env python3
"""Recent native CLUES2 selection inference for audited target iSAFE candidates."""
from pathlib import Path
from types import SimpleNamespace
import collections,csv,fcntl,hashlib,importlib.util,json,math,os,runpy,shutil,subprocess,sys,time,traceback
import numpy as np

ROOT=Path(__file__).resolve().parents[1];B=ROOT.parents[1]
OLD=B/'selection_scans/clues2_north_fst_trajectories_20261107'
AGE=B/'selection_scans/relate_north_current_windows_20261107'
RELATE=B/'tools/relate/relate_v1.2.4_x86_64_static'
CLUES=B/'tools/CLUES2';PY=B/'tools/clues2_env/bin/python'
def load(name,path):
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s)
    sys.modules[name]=m;s.loader.exec_module(m);return m
h=load('cis50_helpers',ROOT/'software/resource_helpers.py')
def marker(i):return h.read(ROOT/'design/selected_markers.json')[i-1]
def config():return h.read(ROOT/'design/contract.json')

def prepare(i):
    assert not h.stopped(),'User stopped'
    h.verify();q=marker(i);out=h.directory('prepare',i);out.mkdir(parents=True,exist_ok=True)
    if h.done('prepare',i):return
    a=out/f'attempt_{os.environ.get("SLURM_JOB_ID","local")}_{time.time_ns()}'
    a.mkdir();start=time.monotonic();bg=h.read(OLD/'coalescence'/q['target']/'completion.json')
    assert h.digest(bg['coal'])==bg['coal_sha256']
    def finish(state,**kw):
        h.write(out/'completion.json',dict(state=state,marker_id=i,marker=q,seconds=time.monotonic()-start,**kw))
    if q['focal_fixed']:
        finish('not_estimable_fixed',reason='Native focal CLUES requires0<p<1;primary retained without replacement');return
    h.write(out/'status.json',dict(state='sampling_or_reusing_focal_branch_lengths',marker_id=i,start=time.time()))
    ci=int(q['chrom'].split('_')[-1]);p=int(q['position1']);source=h.read(ROOT/'design/focal_tree_reuse.json').get(str(i))
    retained=a/'full_retained.newick';sampling={}
    if source:
        assert h.digest(source['source_retained_newick'])==source['source_sha256']
        shutil.copy2(source['source_retained_newick'],retained)
        sampling=dict(reused=True,source=source)
    else:
        prefix=a/'sampled'
        h.run(['bash',RELATE/'scripts/SampleBranchLengths/SampleBranchLengths.sh',
            '-i',bg['prefix']+f'_chr{ci}','-o',prefix,'--mu','1.5e-8','--coal',bg['coal'],
            '--num_samples','200','--format','n','--first_bp',str(p),'--last_bp',str(p),
            '--seed',str(q['seed'])],a,a/'sampling.log')
        block=AGE/'inputs'/q['chrom']/f'block_{(p-1)//1000000:03d}.npz'
        with np.load(block) as z:
            j=int(np.searchsorted(z['positions'],p-1));assert z['positions'][j]==p-1
            full=z['haplotypes'][j,:36] if q['target']=='anc' else z['haplotypes'][j,36:]
        expected=[q['dated_derived_base'] if x else q['ancestral_proxy'] for x in full]
        with Path(str(prefix)+'.sites').open() as f:
            names=next(f).split()[1:];site=[x.split()[1] for x in f if x.strip() and x.split()[0]==str(p)]
        if names!=list(map(str,range(len(full)))) or len(site)!=1 or list(site[0])!=expected:
            finish('not_estimable_mapping',reason='Sampler omitted/changed original full focal SNP states;no allele edits accepted');return
        lines=Path(str(prefix)+'.newick').read_text().splitlines();header=[x for x in lines if x.startswith('#')]
        trees=[x for x in lines if x and not x.startswith('#')][100::5]
        assert len(trees)==20;retained.write_text(header[0]+'\n'+'\n'.join(trees)+'\n')
        sampling=dict(reused=False,full_trees_sampled=200,burnin=100,thin=5,retained=20)
    prune=load('cis50_prune',ROOT/'software/called_tree_input.py')
    pruned=a/'called_retained.newick';nfull=36 if q['target']=='anc' else 56
    audit=prune.prune_retained(retained,pruned,q['called_original_haplotype_indices'],nfull)
    derived=np.array(q['derived_called_haplotypes'],int)
    assert 0<derived.mean()<1 and derived.mean()==q['target_frequency']
    (a/'derived.txt').write_text(''.join(f'{x}\n' for x in derived))
    h.run([PY,ROOT/'software/relate_to_clues_compat.py','--RelateSamples',pruned,
           '--DerivedFile',a/'derived.txt','--out',a/'converted'],a,a/'conversion.log')
    edits=a/'converted_derived.txt'
    if edits.exists() and not np.array_equal(np.loadtxt(edits,dtype=int),derived):
        finish('not_estimable_mapping',reason='Converter requires allele-state changes;original called genotypes retained',sampling=sampling,pruning=audit);return
    times=a/'converted_times.txt';text=times.read_text()
    assert len(text.splitlines())==40,'Modern sample conversion should have40event rows'
    times.write_text('\n\n'+text)
    sys.path.insert(0,str(CLUES));native=load('cis50_input_check',ROOT/'software/inference_io_diagnostics.py')
    args=SimpleNamespace(times=str(times),popFreq=q['target_frequency'],ancientSamps=None,ancientHaps=None,
        tCutoff=50000,coal=bg['coal'],N=None,df=450,timeBins=['20000'],h=.5)
    tb,events,epochs,ne,f,*_=native.load_data(args)
    assert len(epochs)==50000 and len(ne)==50000 and events.shape[2]==20
    assert np.isfinite(ne).all() and (ne>0).all() and list(tb[:2])==[0,20000]
    finish('complete',times=str(times),times_sha256=h.digest(times),coal=bg['coal'],coal_sha256=bg['coal_sha256'],
        pop_frequency=float(derived.mean()),called_haplotypes=len(derived),derived_copies=int(derived.sum()),
        ancestry_copies=int(len(derived)-derived.sum()),sampling=sampling,pruning=audit,
        converter_allele_edits=0,modern_sample_times=True)

def infer():
    np.random.seed(int(sys.argv[2]));path=ROOT/'software'/('inference_optimizer_refine.py' if sys.argv[1]=='infer_refine' else 'inference_io_diagnostics.py')
    sys.argv=[str(path)]+sys.argv[3:];assert '--noAlleleTraj' in sys.argv
    sys.path.insert(0,str(CLUES));runpy.run_path(str(path),run_name='__main__')

def fit(i):
    assert not h.stopped(),'User stopped'
    h.verify();q=h.case(i);out=h.directory('fit',i);out.mkdir(parents=True,exist_ok=True)
    if h.done('fit',i):return
    prep=h.read(h.directory('prepare',q['marker_id'])/'completion.json')
    if prep['state']!='complete':
        h.write(out/'completion.json',dict(state='not_estimable',case=q,reason=prep.get('reason',prep['state'])));return
    assert h.digest(prep['times'])==prep['times_sha256'] and h.digest(prep['coal'])==prep['coal_sha256']
    a=out/f'attempt_{os.environ.get("SLURM_JOB_ID","local")}_{time.time_ns()}';a.mkdir();prefix=a/'inference';start=time.monotonic()
    cmd=[PY,'-u','-I','-B',Path(__file__).resolve(),'infer',str(q['seed']),
        '--times',prep['times'],'--coal',prep['coal'],'--popFreq',str(prep['pop_frequency']),
        '--out',prefix,'--tCutoff','50000','--df','450','--h','0.5','--sMax','0.1',
        '--CI','0.95','--noAlleleTraj']
    if q['model']=='two_epoch':cmd+=['--timeBins','20000']
    h.write(out/'status.json',dict(state='native_CLUES2_selection_only',case_id=i,marker_id=q['marker_id'],start=time.time()))
    h.run(cmd,a,a/'inference.log')
    result=h.rows(Path(str(prefix)+'_inference.txt'))[0];ci=h.rows(Path(str(prefix)+'_CI.txt'))
    opt=h.read(Path(str(prefix)+'_optimizer.json'));flags=[]
    optimization_attempts=[dict(prefix=str(prefix),optimizer=opt,logLR=result['logLR'])]
    if not opt['success']:
        refined=a/'refined';command=list(cmd);command[command.index('infer')]='infer_refine';command[command.index('--out')+1]=refined
        h.run(command,a,a/'refinement.log')
        r2=h.rows(Path(str(refined)+'_inference.txt'))[0];opt2=h.read(Path(str(refined)+'_optimizer.json'))
        optimization_attempts.append(dict(prefix=str(refined),optimizer=opt2,logLR=r2['logLR']))
        if float(r2['logLR'])>=float(result['logLR']):
            prefix=refined;result=r2;opt=opt2;ci=h.rows(Path(str(prefix)+'_CI.txt'))
    values=[float(result[f'SelectionMLE{k}']) for k in range(1,q['parameters']+1)]
    assert math.isfinite(float(result['logLR'])) and all(math.isfinite(x) and abs(x)<=.10001 for x in values)
    assert float(result[f'Epoch{q["parameters"]}_end'])==50000
    if q['model']=='two_epoch':assert float(result['Epoch1_end'])==20000
    if not opt['success']:flags.append('native_optimizer_nonconvergence')
    if float(result['logLR'])<-.001:flags.append('selected_optimization_worse_than_neutral')
    if any(abs(x)>.0998 for x in values):flags.append('selection_search_boundary')
    if 'Poor fit of normal distribution' in (a/'inference.log').read_text():flags.append('normal_approximation_warning')
    for c in ci:
        vals=[float(v) for k,v in c.items() if k!='Epoch']
        if not all(math.isfinite(x) for x in vals):flags.append('nonfinite_normal_CI')
        elif min(vals)<-.1 or max(vals)>.1:flags.append('normal_CI_exceeds_selection_search_range')
    assert not Path(str(prefix)+'_post.txt').exists(),'Trajectory reconstruction was not authorized'
    h.write(out/'completion.json',dict(state='complete',case=q,inference=result,confidence_intervals=ci,
        optimizer=opt,flags=sorted(set(flags)),seconds=time.monotonic()-start,prefix=str(prefix),
        optimization_attempts=optimization_attempts,
        source_preparation=str(h.directory('prepare',q['marker_id'])/'completion.json'),no_trajectory_generated=True))

def report():
    rr=[];by=collections.defaultdict(list)
    for q in h.cases():
        z=h.read(h.directory('fit',q['case_id'])/'completion.json')
        r=dict(case_id=q['case_id'],marker_id=q['marker_id'],task_id=q['task_id'],target=q['target'],
            window_class=q['diploshic_class'],chrom=q['chrom'],position1=q['position1'],
            derived_base=q['dated_derived_base'],isafe_rank=q['isafe_rank'],isafe_score=q['isafe_score'],
            target_frequency=q['target_frequency'],paired_frequency=q['paired_frequency'],enrichment=q['enrichment'],
            called_fraction_anc=q['called_fraction_anc'],called_fraction_der=q['called_fraction_der'],
            model=q['model'],state=z['state'],reason=z.get('reason',''))
        if z['state']=='complete':
            native=z['inference'];cis=z['confidence_intervals'];flags=z['flags']
            r.update(logLR=float(native['logLR']),AIC_relative_to_neutral=2*q['parameters']-2*float(native['logLR']),
                s_recent=float(native['SelectionMLE1']),s_older=float(native[f'SelectionMLE{q["parameters"]}']),
                recent_lower95=cis[0]['95%_lower'],recent_upper95=cis[0]['95%_upper'],
                older_lower95=cis[-1]['95%_lower'],older_upper95=cis[-1]['95%_upper'],
                optimizer_success=z['optimizer']['success'],flags=';'.join(flags))
        rr.append(r);by[q['marker_id']].append(r)
    h.table(ROOT/'results/selection_coefficients.tsv',rr)
    comparisons=[]
    for marker_id,v in sorted(by.items()):
        c=next(x for x in v if x['model']=='constant');t=next(x for x in v if x['model']=='two_epoch')
        result=dict(marker_id=marker_id,target=t['target'],window_class=t['window_class'],chrom=t['chrom'],position1=t['position1'])
        if c['state']!='complete' or t['state']!='complete':result.update(state='not_estimable',reason=t.get('reason') or c.get('reason'))
        else:
            delta=c['AIC_relative_to_neutral']-t['AIC_relative_to_neutral'];flags=[]
            if t['logLR']<c['logLR']-.001:flags.append('two_epoch_fit_worse_than_nested_constant')
            if c['flags'] or t['flags']:flags.append('native_fit_or_CI_warning')
            result.update(state='complete',delta_AIC_constant_minus_two=delta,preferred_model='two_epoch' if delta>0 else 'constant',
                weak_AIC_separation=abs(delta)<2,s_recent=t['s_recent'],s_older=t['s_older'],
                s_recent_minus_older=t['s_recent']-t['s_older'],flags=';'.join(flags))
        comparisons.append(result)
    h.table(ROOT/'results/epoch_model_comparison.tsv',comparisons)
    summary=[]
    for target in ['anc','der']:
        for cl in ['hard','soft']:
            v=[x for x in comparisons if x['target']==target and x['window_class']==cl]
            z=[x for x in v if x['state']=='complete']
            summary.append(dict(target=target,window_class=cl,selected_segregating_markers=len(v),estimable=len(z),
                median_s_recent=float(np.median([x['s_recent'] for x in z])) if z else '',
                median_s_older=float(np.median([x['s_older'] for x in z])) if z else '',
                median_within_marker_recent_minus_older=float(np.median([x['s_recent_minus_older'] for x in z])) if z else '',
                two_epoch_preferred=sum(x['preferred_model']=='two_epoch' for x in z),
                two_epoch_delta_AIC_above2=sum(x['delta_AIC_constant_minus_two']>2 for x in z),
                fit_or_CI_flags=sum(bool(x['flags']) for x in z)))
    h.table(ROOT/'results/group_summary.tsv',summary)
    h.write(ROOT/'results/completion.json',dict(state='native_selection_fits_and_tables_complete',
        source_windows=1213,selected_segregating_markers=len(by),estimable=sum(x['state']=='complete' for x in comparisons),
        no_trajectory_generated=True,time=time.time(),inference_scope='Candidate-linkedalleles,notknowncausalmutations;descriptivegroupcomparisons;nativeCIsconditionalandapproximate'))
    update_docs('Recent selection fits and automatic model/parameter tables complete; inspect numerical flags before biological interpretation.')

def monitor():
    with (ROOT/'design/monitor.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:return
        start=time.monotonic();cfg=config();markers=cfg['fit_marker_ids'];cases=h.cases()
        while not h.stopped():
            try:
                first_ready=h.ensure('prepare',cfg['initial_prepare_ids'])
                if first_ready:h.ensure('prepare',markers)
                available=[]
                for q in cases:
                    if not h.done('prepare',q['marker_id']):continue
                    prep=h.read(h.directory('prepare',q['marker_id'])/'completion.json')
                    if prep['state']=='complete':available.append(q['case_id']);continue
                    # No likelihood exists for this frozen marker input. Preserve a
                    # terminal record without allocating an empty inference job.
                    if not h.done('fit',q['case_id']):
                        out=h.directory('fit',q['case_id']);out.mkdir(parents=True,exist_ok=True)
                        h.write(out/'completion.json',dict(state='not_estimable',case=q,
                            reason=prep.get('reason',prep['state']),scheduler_skipped_unusable_input=True))
                if available:h.ensure('fit',available)
                if all(h.done('prepare',i) for i in markers) and all(h.done('fit',q['case_id']) for q in cases):report();return
                h.write(ROOT/'results/status.json',dict(heartbeat=time.time(),monitor_job=os.environ.get('SLURM_JOB_ID'),
                    markers_planned=len(markers),markers_prepared=sum(h.done('prepare',i) for i in markers),
                    model_fits_planned=len(cases),model_fits_terminal=sum(h.done('fit',q['case_id']) for q in cases),
                    markers_with_usable_input=sum(h.done('prepare',i) and h.read(h.directory('prepare',i)/'completion.json')['state']=='complete' for i in markers),
                    horizon_generations=50000,boundary_generations=20000,trajectory_reconstruction=False))
            except Exception as e:h.append(ROOT/'results/monitor_errors.jsonl',dict(error=repr(e),traceback=traceback.format_exc(),time=time.time()))
            if time.monotonic()-start>21*3600:h.launch_monitor(os.environ.get('SLURM_JOB_ID'));return
            time.sleep(45)

def update_docs(status):
    start='<!-- CLUES2_TARGET_ISAFE_RECENT_ACTIVE_20261108 -->';end='<!-- /CLUES2_TARGET_ISAFE_RECENT_ACTIVE_20261108 -->'
    import re
    a=h.read(ROOT/'results/audit_completion.json')
    text=f'''{start}
## Audited target-iSAFE recent selection analysis — 8 November2026

Status: {status} Root:`selection_scans/clues2_north_isafe_recent_selection_20261108/`. User authorized audit of group-specific iSAFE candidates and CLUES2 on suitable targets. The1.1Mbranch remains explicitly stopped;this is a new recent-selection analysis.

The frozen audit examines all1,213current5%diPloSHIC northern own-group hard/soft windows and17,942retained native target-specific iSAFE candidates. Operational inclusion:positive finite iSAFEscore,at least90%original diploid genotypes called in BOTH groups,observed target derived-allele frequency>=0.5,andtarget-minus-paired frequency>=0.20. These define common,focally enriched candidate alleles,not a calibrated probability of a causal target. Highest native iSAFE rank among eligible candidates is selected BEFORE CLUES inference. Descriptive carrier-HAF,haplotype-diversity and candidate-LD diagnostics are exported;no hard-sweep-like homozygosity criterion filters soft candidates. The source is the previously computed target-specific scoring,with published adaptive non-target reference addition where indicated. Existing scoring'smixed-panelMaxFreq0.95andtop20limit remain explicit;no claim of exhaustive fine-mapping. No ancestral-state recoding,highest-AF/FSTfallback,selection-on-ageorCLUES-outcomefilter.

Audit counts:678windows have a primary candidate;130are fixed in the target and remain not estimable by ordinary focal CLUES,with no rarer replacement. The548segregating primaries comprise ancestral147hard/104soft and derived12hard/285soft. Remaining535windows have no candidate passing this screen. Allwindow reasons and alternative-candidateLD remain in results. Candidates are not restricted by mutation-age availability. Earlier SLiM controls had poor iSAFE causal localization,so results remain conditional on nominated markers and cannot establish causal fitness differences across all sweep windows.

At the marker,retain only original nonmissing focal diploids (both haplotypes) and prune/reindex their tips from20sampled focal genealogy trees. Confirm unchanged called genotypes,preserved pairwise/coalescent ages,modern tip ages and exact carrier-state compatibility. Use their observed frequency with those SAME called tips;do not substitute a called-onlyfrequency into a full imputed-tip tree. This matched-input pruning is a project-specific adaptation. Full SNP-genotype/phasing information still informed the underlying genealogy;its uncertainty is not eliminated. Reuse completed focal Relate genomewide coalescence backgrounds and matching branch samples;otherwise sample200branch histories at the exact candidate,burn100,thin5to20. No whole-genome background rerun. Conversion requiring allele-state edits is retained as not estimable,no replacement SNP.

Native CLUES2 fits constant s over0–50,000generations versus two freely estimated coefficients over0–20,000and20,000–50,000. Generation1year,h0.5,physicalmu1.5e-8,df450,|s|<=0.1,95%native normal-approximation confidence intervals. Both signs and neutrality allowed;older s is not fixed0. `--noAlleleTraj` is mandatory:no allele-frequency posterior matrices/trajectories or new full-lifetime inference. Native likelihood and HMM unchanged;I/O adaptations handle existing singleton/empty-row input and expose optimizer status. The author optimizer is tried first. Actual nonconvergence triggers one same-data/same-seed/same-bound refinement with400evaluations per parameter and tighter tolerances;all attempts are retained and the higher-likelihood result is used. This changes optimization effort,not the biological model. Nonconvergence,search boundaries,negativeLRandwide/nonfinite normal intervals are reported,not accepted as precise evidence. Smaller horizon avoids interpreting focal histories before the current North split references.

Compare matched-data AIC=2k−2logLR(k1or2);report constant/two-epoch preference and deltaAIC,not posterior model probability. Primary older/recent s comparisons consistently use the two-epoch fit for each marker. Tables include signed allele-specific s,95%intervals,within-marker recent−older changes,callability/frequency/iSAFErank and allwindow exclusions/numerical flags. Group summaries are descriptive under candidate ascertainment,not calibrated genome-wide significance tests or proof of climate causation. Analyses do not force an increase because a window was classified hard/soft.

Automatic called-input preparation→both native fits→collection/model-comparison/summary tables is authorized. Same-case/seed OOM/time/preemption recovery;code failures held;userstop honored;no artificial concurrency cap. Authoritative status/completion under results. Fixed candidates and mapping failures are not biological simulation failures. Allolddataandunrelatedjobsremainpreserved.

Sources:[iSAFEpaper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6231406/),[authoriSAFEinterface](https://github.com/alek0991/iSAFE),[CLUES2interface](https://github.com/avaughn271/CLUES2),[Vaughn&Nielsen2024 fixed-epoch/AIC example](https://nielsen-lab.github.io/pdfs/papers/clues2.pdf). The frequency/callability/enrichment screen and called-tip matching are explicit Mimulus adaptations,not an exact published replication.
{end}

'''
    for name in ['36_CLUES2_allele_trajectory_analysis_plan.md','20_current_chapter_results_summary.md']:
        p=B/name;s=p.read_text();s=re.sub(re.escape(start)+'.*?'+re.escape(end)+r'\n*','',s,flags=re.S);p.write_text(text+s)

if __name__=='__main__':
    mode=sys.argv[1]
    if mode in ['infer','infer_refine']:infer()
    elif mode=='prepare':prepare(int(sys.argv[2]))
    elif mode=='fit':fit(int(sys.argv[2]))
    elif mode=='monitor':h.verify();monitor()
    elif mode=='launch':h.verify();print(h.launch_monitor())
    elif mode=='report':h.verify();report()
    else:raise ValueError(mode)
