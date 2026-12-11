from common import *
import time

def native_args(cfg,d,cores,out,rp):
    n0=.5e-4/cfg['mu']
    return ['--cores',cores,'--seed',d['seed'],'--knots',cfg['knots'],'--em-iterations',cfg['em_iterations'],
            '-w',cfg['window_size'],'--regularization-penalty',rp,'--timepoints',*cfg['timepoints'],
            '--Nmax',cfg['Nmax_diploid']/n0,'--Nmin',cfg['Nmin_diploid']/n0,'-o',out]

def fit(case,mem):
    d=next(x for x in read(R/'design/datasets.json') if x['id']==case['dataset'])
    cfg=read(R/'design/contract.json');cores=int(os.environ.get('SLURM_CPUS_PER_TASK',cfg['cores']))
    files=[x for x in table(R/'results/input_files.tsv') if x['dataset']==d['id']]
    assert len(files)==14*len(d['distinguished'])
    final=case['stage']=='fit';rp=read(R/f'results/selected/{d["id"]}.json')['regularization'] if final else case['regularization']
    used=[x['path'] for x in files if final or x['chrom'] not in cfg['heldout_chromosomes']]
    held=[x['path'] for x in files if x['chrom'] in cfg['heldout_chromosomes']]
    out=R/f'work/{"fits" if final else "regularization"}/{d["id"]}'
    if not final:out=out/f'rp{rp}'
    out.mkdir(parents=True,exist_ok=True)
    args=native_args(cfg,d,cores,out,rp)
    cmd=[SMCPY,R/'software/run_native.py','estimate',*args,cfg['mu'],*used]
    from prepare_restart import prepare
    plan=prepare(out,cmd,cfg['window_size'],cfg['em_iterations'],os.environ.get('SLURM_JOB_ID','local'),d['id'])
    write(out/'recovery_plan.json',plan)
    write(out/'command.json',dict(argv=list(map(str,cmd)),seed=d['seed'],input_files=used,heldout_files=held))
    begin=time.time()
    # Whole-guttatus n=1322 triggers signed-int32 overflow in the native Wnbj
    # recurrence. Isolated interposition changes only those integer products.
    env=os.environ.copy()
    for name in list(env):
        if name.startswith('SMCPP_RESUME_') or name=='SMCPP_TEST_STOP_AT_ESTEP':env.pop(name)
    env.update(plan['environment'])
    if d['n_individuals']>=512:
        repair=R/'design/native_allocator_repair_20261115'
        assert read(repair/'arithmetic_QA.json')['passed']
        env['LD_PRELOAD']=str(repair/'libwnbj_int64.so')
        env['XDG_CACHE_HOME']=str(repair/'runtime_cache')
        exact=R/'design/moran_basis_normalization_20261116'
        assert (exact/'cache_ready.json').exists(),'Full-sample numerical validation pending'
        if (exact/'cache_ready.json').exists():
            ready=read(exact/'cache_ready.json');assert ready['all4_matrices_finite'] and ready['actual_native_HMM_gate'] and ready['full_sample_analytic_QA']
            env['SMCPP_BALANCED_MORAN_N']='1322'
            assert sha(ready['path'])==ready['sha256']
            env['SMCPP_EXACT_CACHE']=ready['path']
            env['SMCPP_NATIVE_LIBRARY']=str(SMCENV/'lib/python3.10/site-packages/smcpp/_smcpp.cpython-310-x86_64-linux-gnu.so')
            assert sha(env['SMCPP_NATIVE_LIBRARY'])==ready['native_library_sha256']
            assert sha(ready['library_path'])==ready['library_sha256']
            env['LD_PRELOAD']=ready['library_path']+':'+env['LD_PRELOAD']
            write(out/'exact_cache_handoff.json',ready)
        write(out/'numerical_repair.json',dict(source=str(repair/'wnbj_int64.cpp'),library_sha256=sha(repair/'libwnbj_int64.so'),same_inputs_seed_and_author_recurrence=True,only_promote_products_to_int64=True))
    if not plan['training_complete']:
        with (R/f'logs/{case["key"]}.native.log').open('a') as f:run(cmd,stdout=f,stderr=subprocess.STDOUT,env=env)
    for name in list(env):
        if name.startswith('SMCPP_RESUME_'):env.pop(name)
    m=out/'model.final.json';assert m.exists()
    model=read(m);n0=model['model']['N0'];model['project_numerical_bounds']=dict(Nmax_scaled=cfg['Nmax_diploid']/n0,Nmin_scaled=cfg['Nmin_diploid']/n0,Ne_max_diploid=cfg['Nmax_diploid']);m.write_text(json.dumps(model,indent=2)+'\n')
    if final:
        dest=R/f'results/models/{d["id"]}.final.json';dest.parent.mkdir(exist_ok=True);dest.write_bytes(m.read_bytes())
        run([SMCPY,R/'software/export_curve.py',dest,R/f'results/curves/{d["id"]}.tsv'])
        return dict(state='complete',dataset=d['id'],regularization=rp,model=str(dest),model_sha256=sha(dest),seconds=time.time()-begin)
    score=out/'heldout_score.json'
    scorecmd=[SMCPY,R/'software/score.py','--model',m,'--result',score,*native_args(cfg,d,cores,out/'score',rp),cfg['mu'],*held]
    with (R/f'logs/{case["key"]}.score.log').open('a') as f:run(scorecmd,stdout=f,stderr=subprocess.STDOUT,env=env)
    return dict(state='complete',dataset=d['id'],regularization=rp,model=str(m),native_heldout_loglik=read(score)['native_loglik'],seconds=time.time()-begin)

def select(case):
    name=case['dataset'];rows=[read(R/f'results/cases/tune_{name}_rp{rp}.json') for rp in [4,5,6]]
    best=max(rows,key=lambda x:x['native_heldout_loglik'])
    tsv(R/f'results/regularization_comparison/{name}.tsv',rows)
    write(R/f'results/selected/{name}.json',dict(state='selected',dataset=name,regularization=best['regularization'],rule='highest native heldout chromosome loglik;all3retained',native_heldout_loglik=best['native_heldout_loglik']))
    return read(R/f'results/selected/{name}.json')

def summarize():
    datasets=read(R/'design/datasets.json');report=[]
    for d in datasets:
        p=R/f'results/models/{d["id"]}.final.json';assert p.exists()
        curve=R/f'results/curves/{d["id"]}.tsv';assert curve.exists()
        report.append(dict(dataset=d['id'],n_individuals=d['n_individuals'],fourfold_L=int(next(x['L'] for x in table(R/'results/input_summary.tsv') if x['dataset']==d['id'])),model=str(p),curve=str(curve),bootstrap_CI=False))
    tsv(R/'results/history_inventory.tsv',report)
    write(R/'results/native_completion.json',dict(state='native_inference_complete',datasets=len(report),exact_parent_fourfold_coordinates=True,sampling='14 completed datasets reused;4 saved representative sets refitted',point_curves_only=True,scientific_adequacy_not_established=True))
    return read(R/'results/native_completion.json')

def figures(case):
    scope=case['scope']
    with (R/f'logs/{case["key"]}.R.log').open('w') as f:
        run(['bash',R/'software/plot.sh',scope],stdout=f,stderr=subprocess.STDOUT)
    # PDF audit dependencies live in the existing reporting environment.
    run([B/'tools/discoal_report_env/bin/python',R/'software/audit_figures.py',scope],stdout=subprocess.DEVNULL)
    rows=[]
    for name,info in read(R/f'design/figure_workflow_20261115/export_manifest_{scope}.json').items():
        rows.append(dict(name=name,scope=scope,width_mm=info['width_mm'],height_mm=info['height_mm'],pdf=str(R/f'figures/{name}.pdf'),uncertainty='No bootstrap CI',visual_review='pending'))
    tsv(R/f'results/figure_inventory_{scope}.tsv',rows)
    if scope=='all':
        from finalize_report import finalize
        finalize()
        write(R/'results/completion.json',dict(state='inference_and_automated_figure_QA_complete_visual_review_pending',datasets=18,figure_families=len(rows),point_curves_only=True,scientific_adequacy_not_established=True))
    return dict(state='complete',scope=scope,figures=len(rows),automated_QA=True,visual_review_pending=True)


def cache(case,mem):
    if case.get('balanced'):
        exact=R/'design/moran_basis_normalization_20261116'
        assert read(exact/'small_n_QA.json')['passed']
        if (exact/'n1322.building.bin.X0balanced.bin').exists() and not (exact/'n1322.balanced.bin').exists():
            assert read(exact/'symmetry_QA.json')['passed']
            run([PYTHON,exact/'assemble_symmetry.py'])
        with (R/'logs/balanced_cache_builder.log').open('a') as f:
            run(['bash',exact/'build_and_gate.sh'],stdout=f,stderr=subprocess.STDOUT)
        return read(exact/'cache_ready.json')
    exact=R/'design/exact_cache_parallel_20261116'
    for name in ['matrix_parity_v2_QA.json','integration_v2_QA.json']:
        assert read(exact/name)['passed']
    env=os.environ.copy();env['LD_PRELOAD']=str(R/'design/native_allocator_repair_20261115/libwnbj_int64.so')
    with (R/'logs/exact_cache_builder.log').open('a') as f:
        run([SMCPY,exact/'build_cache.py'],stdout=f,stderr=subprocess.STDOUT,env=env)
    return read(exact/'cache_ready.json')
