"""Prelaunch biological/seed/exclusion and scheduling-contract checks."""
from pathlib import Path
import ast,json,sys,tempfile,shutil
import numpy as np

R=Path(__file__).resolve().parents[1];B=R.parent
sys.path.insert(0,str(R/'software'))
import controller as C
from prepare import parameter_names


def main():
    C.verify();m=C.native();old=C.OLD
    assert C.digest(R/'software/native_workflow.py')==C.digest(old/'software/native_workflow.py')
    assert m.ROOT==R and m.BASE==B and m.SELF==R/'software/controller.py'
    assert m.WORKER_CPUS==m.FSC_BATCHES==30
    assert C.CONFIGS==['SI_N3','IM_N3','AM_N3','SC_N3']
    contract=C.read(R/'design/contract.json');parent=C.read(old/'design/contract.json')
    for key in ['mutation_rate','generation_years','search_ranges','migration_bidirectional','migration_active_epochs','size_and_migration_change_times_independent','FSC_SFS_options']:
        assert contract[key]==parent[key],key
    assert contract['search_ranges']['split_generations']==[1000,5000000.0]
    tasks=C.read(R/'design/initial_tasks.json');exclude=C.read(R/'design/exclusion.json')
    assert len(tasks)==400 and all(sum(t['config']==c for t in tasks)==100 for c in C.CONFIGS)
    old_native=C.module('old_seed_definition',old/'software/controller.py')
    hashes=set();warm=0
    for t in tasks:
        key=f'start/{t["config"]}/{t["replicate"]:04d}'
        assert t['seed']==C.seed(key) and t['seed']!=old_native.seed(key)
        if not t['init']:continue
        assert t['old_source']!=exclude['source_case'] and t['old_ancestor']!=exclude['ancestor_start']
        assert C.digest(t['init'])!=exclude['source_pv_sha256']
        lines=Path(t['init']).read_text().splitlines();names=lines[0].split();values=list(map(float,lines[1].split()));z=dict(zip(names,values))
        assert names==parameter_names(t['config']) and len(z)==len(names)
        assert all(np.isfinite(list(z.values())))
        assert all(200<=v<=20000000 and v.is_integer() for k,v in z.items() if k.startswith('N'))
        assert 1000<=z['TSPLIT']<=5000000
        for g in ['A','D']:assert 1<=z['T'+g+'1']<=z['T'+g+'2']<=z['TSPLIT']
        model=t['config'].split('_')[0]
        if model!='SI':
            assert all(1e-8<=v<=1e-3 for k,v in z.items() if k.startswith('M'))
            if model=='AM':assert 1<=z['TFLOW']<=z['TMCHANGE']<=z['TSPLIT']
            elif model=='SC':assert 1<=z['TMCHANGE']<=z['TFLOW']<=z['TSPLIT']
            else:assert 1<=z['TMCHANGE']<=z['TSPLIT']
        warm+=1;hashes.add(C.digest(t['init']))
    assert warm==200 and len(hashes)>=180
    for c in C.CONFIGS:
        for ext in ['tpl','est']:assert C.digest(R/f'design/models/{c}/north.{ext}')==C.digest(old/f'design/models/{c}/north.{ext}')
    blocks=np.load(R/'inputs/block_sfs.npz')
    assert blocks['spectra'].shape==(257,21,21)
    for role,count in [('fit',205),('heldout',52)]:
        keep=blocks['roles']==role;assert int(keep.sum())==count
        obs=m.readfs(R/f'inputs/{role}_MSFS.obs')
        assert np.allclose(blocks['spectra'][keep].sum(0),obs,atol=1e-7,rtol=1e-10)
        assert obs[0,0]>0 and obs[20,20]==0
    assert C.array_expression(list(range(1,501)))=='1-500'
    assert '%' not in C.array_expression(list(range(1,501)))
    # The live worker is the exact original. The adapter changes roots,
    # initialization manifests, case expansion and conditional reporting only.
    original=ast.parse((old/'software/native_workflow.py').read_text())
    copied=ast.parse((R/'software/native_workflow.py').read_text())
    assert ast.dump(original,include_attributes=False)==ast.dump(copied,include_attributes=False)
    # Exercise the actual conditional bootstrap expansion even when the
    # original analyst's optimization-recovery flag is False; submit no jobs.
    with tempfile.TemporaryDirectory(prefix='fscR_bootstrap_fixture_') as tmp:
        trial=Path(tmp);(trial/'inputs').mkdir();(trial/'design').mkdir()
        (trial/'inputs/block_sfs.npz').symlink_to(R/'inputs/block_sfs.npz')
        shutil.copyfile(R/'design/exclusion.json',trial/'design/exclusion.json')
        chosen=[t['init'] for t in tasks if t['config']=='IM_N3' and t['replicate']<=5]
        fit=dict(working_AIC_winner='IM_N3',models={'IM_N3':dict(summary={'stable_likelihood_recovery':False},candidate_pvs=chosen)})
        actual_root=C.R
        try:
            C.R=trial;bootstrap=C.bootstrap_cases(m,fit)
        finally:C.R=actual_root
        assert len(bootstrap)==1000
        assert all(sum(q.get('bootstrap')==b for q in bootstrap)==10 for b in range(1,101))
        assert sum('init' in q for q in bootstrap)==500
        draws=C.read(trial/'design/bootstrap_draws.json')
        for draw in draws:
            idx=draw['source_indices'];assert len(idx)==205 and all(blocks['roles'][i]=='fit' for i in idx)
            expected=blocks['spectra'][idx].sum(0)
            actual=m.readfs(trial/f'inputs/bootstrap/{draw["bootstrap"]:04d}_MSFS.obs')
            assert np.allclose(actual,expected,atol=1e-6,rtol=1e-10)
    # A long monitor must create a successor rather than returning its own
    # still-live job ID at renewal time. Capture native argv without Slurm I/O.
    captured=[];original_output=C.subprocess.check_output;original_write=C.write
    try:
        C.subprocess.check_output=lambda args,**kwargs: captured.append(args) or 'fixture_job\n'
        C.write=lambda *args,**kwargs:None
        assert C.submit_monitor(after='12345')=='fixture_job'
    finally:
        C.subprocess.check_output=original_output;C.write=original_write
    assert '--dependency=afterany:12345' in captured[0]
    C.write(R/'design/technical_fixtures.json',dict(passed=True,
        exact_native_worker_and_likelihood_source=True,all_templates_search_bounds_units_unchanged=True,
        exact_original_fourfold_block_SFS_and_exposure=True,
        historical1440807_fit_and_ancestor_absent_from_warm_seeds=True,
        original1440807_age_region_still_in_search_support=True,
        independent_new_seeds=True,all200_warm_start_physical_constraints_passed=True,
        all4models_three_Ne_epochs_only=True,active_flow_two_bidirectional_epochs=True,
        no_artificial_concurrency_cap=True,compressed_array_coverage=True,
        bootstrap_is_conditional_with_recovery_warning_not_suppressed=True,
        actual100resample1000case_parity_and_heldout_exclusion=True,
        monitor_successor_dependency_preserves_continuation=True))
    print((R/'design/technical_fixtures.json').read_text())


if __name__=='__main__':main()
