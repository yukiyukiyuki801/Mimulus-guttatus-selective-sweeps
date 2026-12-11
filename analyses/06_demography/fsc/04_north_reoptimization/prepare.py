"""Read-only parent reuse and declared alternative/FSC-global starting states."""
from pathlib import Path
import csv, json, math, shutil, sys, time
import numpy as np

R=Path(__file__).resolve().parents[1];B=R.parent
sys.path.insert(0,str(R/'software'))
import controller as C


def perturb(config,source,rng):
    z={k:float(v) for k,v in source.items() if k not in ['MaxEstLhood','MaxObsLhood']}
    model=config.split('_')[0]
    for key in z:
        if key.startswith('N'):z[key]=int(np.clip(round(z[key]*math.exp(rng.normal(0,.2))),200,20000000))
        elif key.startswith('M'):z[key]=float(np.clip(z[key]*math.exp(rng.normal(0,.3)),1e-8,1e-3))
    z['TSPLIT']=int(np.clip(round(z['TSPLIT']*math.exp(rng.normal(0,.2))),1000,5000000))
    for g in ['A','D']:
        z['T'+g+'2']=int(np.clip(round(z['T'+g+'2']*math.exp(rng.normal(0,.2))),1,z['TSPLIT']))
        z['T'+g+'1']=int(np.clip(round(z['T'+g+'1']*math.exp(rng.normal(0,.2))),1,z['T'+g+'2']))
    if model!='SI':
        if model in ['AM','SC']:z['TFLOW']=int(np.clip(round(z['TFLOW']*math.exp(rng.normal(0,.2))),1,z['TSPLIT']))
        low,high=((z['TFLOW'],z['TSPLIT']) if model=='AM' else (1,z['TFLOW']) if model=='SC' else (1,z['TSPLIT']))
        z['TMCHANGE']=int(np.clip(round(z['TMCHANGE']*math.exp(rng.normal(0,.2))),low,high))
    return z


def parameter_names(config):
    lines=(C.OLD/f'design/models/{config}/north.est').read_text().splitlines();active=False;out=[]
    for line in lines:
        if line.startswith('[PARAMETERS]'):active=True;continue
        if line.startswith('['):active=False
        if active and line.strip() and not line.startswith('//'):out.append(line.split()[1])
    return out


def main():
    assert not (R/'design/contract.json').exists(),'Existing run: do not overwrite'
    for name in ['fit_MSFS.obs','heldout_MSFS.obs','block_sfs.npz','blocks.tsv','completion.json']:
        (R/'inputs'/name).symlink_to(C.OLD/'inputs'/name)
    old=C.read(C.OLD/'cases/refine/AM_N3/0001/completion.json')
    parent=old['case']['parent_key']
    exclusion=dict(reason='User-requested omission of the one historical902264-generation optimized fit and its old starting lineage from reuse',
        source_case='refine/AM_N3/0001',ancestor_start=parent,source_pv=old['pv'],source_par=old['par'],
        source_pv_sha256=C.digest(old['pv']),source_par_sha256=C.digest(old['par']),
        historical_split=old['parameters']['TSPLIT'],old_results_preserved=True,
        no_split_age_region_excluded=True,independent_old_split_rediscovery_eligible=True)
    C.write(R/'design/exclusion.json',exclusion)
    tasks=[];seed_dir=R/'inputs/initial_values';seed_dir.mkdir(exist_ok=True)
    for config in C.CONFIGS:
        dest=R/'design/models'/config;dest.mkdir(parents=True,exist_ok=True)
        for ext in ['tpl','est']:shutil.copyfile(C.OLD/f'design/models/{config}/north.{ext}',dest/f'north.{ext}')
        with (C.OLD/f'results/models/{config}/rescored_finalists.tsv').open() as f:
            ranked=list(csv.DictReader(f,delimiter='\t'))
        eligible=[]
        for q in ranked:
            p=C.read(C.OLD/'cases'/q['source_key']/'completion.json')
            if q['source_key']==exclusion['source_case'] or p['case'].get('parent_key')==parent:continue
            eligible.append((q,p))
        assert len(eligible)>=5
        order=parameter_names(config)
        for i in range(1,41):
            task=dict(config=config,replicate=i,role='fresh_optimization',seed=C.seed(f'start/{config}/{i:04d}'))
            if i<=20:
                q,p=eligible[(i-1)%5];path=seed_dir/f'{config}_{i:02d}.pv'
                if i<=5:shutil.copyfile(p['pv'],path);mode='exact_nonexcluded_finalist'
                else:
                    z=perturb(config,p['parameters'],np.random.default_rng(task['seed']+777))
                    path.write_text('\t'.join(order)+'\n'+'\t'.join(format(z[k],'.15g') for k in order)+'\n');mode='jointly_perturbed_nonexcluded_finalist'
                task.update(init=str(path),initialization=mode,old_source=q['source_key'],old_ancestor=p['case'].get('parent_key'),
                    source_pv_sha256=C.digest(p['pv']),init_sha256=C.digest(path))
            else:task.update(initialization='fresh_native_global_log_search',init=None)
            tasks.append(task)
    C.write(R/'design/initial_tasks.json',tasks)
    base=C.read(C.OLD/'design/contract.json')
    base.update(authorized_by='User9November2026:remove old902k single result from working selection,redooptimization/modelcomparison/bootstrap',
        scope='Independent optimizer-lineage-exclusion sensitivity; historical results retained',
        Ne_epoch_comparison=[3],starts_per_configuration=40,exact_nonexcluded_warm_starts=5,
        perturbed_nonexcluded_warm_starts=15,fresh_native_global_starts=20,
        start_coalescent_genealogies=100000,start_ECM_cycles=60,refine_top=10,
        refine_genealogies=1000000,refine_cycles=100,rescore_per_finalist=5,rescore_genealogies=5000000,
        worker_cpus=30,FSC_batches=30,exclusion=exclusion,
        bootstrap=dict(replicates=100,physical_block_bp=1000000,working_model_only=True,
            starts_per_resample=10,warm_starts=5,random_starts=5,refine_best=2,
            refine_genealogies=1000000,refine_cycles=80,rescores_per_refined=3,rescore_genealogies=2000000,
            release_condition='After complete fresh original-data model selection; user-requested conditional bootstrap, existing stability warnings remain visible',
            interpretation='Conditional block-bootstrap uncertainty; not model-averaged or proof the excluded point is erroneous'),
        resources=dict(worker_cpus=30,initial_memory_mb=4096,initial_minutes=480,
            no_concurrency_cap=True,automatic_same_case_resource_recovery=True,monitor_priority_cpu=1,memory_mb=1024),
        sources=['https://journals.plos.org/plosgenetics/article?id=10.1371/journal.pgen.1003905',
            'https://academic.oup.com/bioinformatics/article/37/24/4882/6308558'])
    C.write(R/'design/contract.json',base)
    C.write(R/'design/input_hashes.json',{str(R/'inputs'/name):C.digest(R/'inputs'/name)
        for name in ['fit_MSFS.obs','heldout_MSFS.obs','block_sfs.npz']})
    sources=list((R/'software').glob('*.py'))+[R/'design/contract.json',R/'design/exclusion.json',R/'design/initial_tasks.json',
        B/'tools/fsc27_env/bin/fsc27093',C.OLD/'software/workflow.py',
        B/'selection_scans/slim_north_demography_four_models_q100_20261106/software/observables.py']
    sources+=list(seed_dir.glob('*.pv'))+list((R/'design/models').glob('*/north.*'))
    C.write(R/'design/source_hashes.json',{str(p):C.digest(p) for p in sources})
    C.write(R/'results/preparation.json',dict(state='prepared',initial_optimizations=160,N3_only=True,
        old902k_fit_and_ancestor_not_reused=True,old_age_range_remains_allowed=True,time=time.time()))
    print('Prepared160 fresh FSC optimizations; historical902k lineage excluded from seeding only.')


if __name__=='__main__':main()
