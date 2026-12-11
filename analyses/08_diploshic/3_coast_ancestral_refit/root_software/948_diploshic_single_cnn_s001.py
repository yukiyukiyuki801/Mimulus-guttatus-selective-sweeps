#!/usr/bin/env python3
"""Six own-group references with s>=.001 and the user-preferred single CNN.

Preserves the old literature branch and reuses its accepted neutral backgrounds,
feature code, technical evidence, and eligible northern reference histories.
"""
import csv
import fcntl
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from types import SimpleNamespace

import numpy as np

BASE = Path(os.environ.get('CH4_BASE', Path.cwd())).resolve()
SOURCE = BASE / 'selection_scans/diploshic_coast_anc_moments_refit_20261110/literature_source'
ROOT = BASE / 'selection_scans/diploshic_coast_anc_moments_refit_20261110'
NAME = '948_diploshic_single_cnn_s001.py'
BRANCH = 'single_cnn_s001_20261101'
GROUPS = ['north_der_node968', 'coast_anc_node997', 'coast_der_node1057',
          'north_anc_node672', 'south_anc_node1145_noSCH', 'south_der_node1194']
COUNTS = dict(train=2430, early_stop=270, model_selection=300, final_test=500)
CLASSES = ['hard', 'neutral', 'soft', 'linkedSoft', 'linkedHard']
MECHS = ['neutral', 'hard', 'linkedHard', 'standing05', 'linkedStanding05']
PY = BASE / 'tools/diploshic_env/bin/python'


def read(path):
    return json.loads(Path(path).read_text())


def write(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def prod(group):
    assert group in GROUPS
    return ROOT / 'groups' / group / 'production'


def heldout_only():
    policy=ROOT/'design/evaluation_policy.json'
    return policy.exists() and read(policy).get('evaluation_role')=='model_selection'


def control():
    module = load(ROOT / 'software/943_diploshic_literature_training.py', 's001_controller')
    module.prod = prod
    original_guard = module.guard
    module.guard = lambda path: guard(path, original_guard)
    module.batch = batch
    module.note = note
    module.selection_held_for_northern_review = lambda group: False
    module.predict = predict
    module.start_empirical_parallel = lambda group: batch(group, 'empirical_parallel', 'empirical', mem=8, cpus=4, hours=2)
    original_reference_module = module.module
    def scheduled_reference(group):
        reference = original_reference_module(group)
        if int(os.environ.get('DSHIC_MAX_NEW_REPLICATES', '0')):
            adapter = load(ROOT/'software/long_runtime_adapter_20261105.py', 'long_runtime_adapter')
            reference = adapter.install(reference)
        return reference
    module.module = scheduled_reference
    original_load = module.load
    module.load = lambda path, name: SimpleNamespace(fingerprint=lambda group: fingerprint(group)) if Path(path).name == '946_diploshic_parallel_empirical.py' else original_load(path, name)
    return module


def guard(path, original_guard=None):
    path = Path(path)
    cfg = read(path / 'design/contract.json')
    group = cfg['group']
    assert path.resolve() == prod(group).resolve()
    if original_guard is None:
        module = load(ROOT / 'software/943_diploshic_literature_training.py', 's001_guard_base')
        module.prod = prod
        original_guard = module.guard
    if group == 'coast_anc_node997':
        accepted = load(ROOT/'software/refit_background_guard.py','refit_authorization_guard').validate_run(path)
    else:
        accepted = original_guard(path)
    contract = read(ROOT / 'design/contract.json')
    assert contract['groups'] == GROUPS and contract['s_log_uniform'] == [.001, .1]
    assert cfg['selection_prior_branch'] == BRANCH
    assert cfg['s_log_uniform'] == contract['s_log_uniform']
    assert cfg['counts_per_class'] == COUNTS == contract['counts_per_class']
    assert cfg['fixation_age_generations_uniform'] == [0, .004 * cfg['background']['history']['reference_diploid_Ne']]
    assert cfg['standing_f0_uniform'] == {'band05': [1e-8, .05]}
    assert cfg['region_bp'] == 550000 and cfg['target_bp'] == 50000 and cfg['target_subwindow'] == 5
    assert cfg['generation_years'] == 1 and not cfg['recurrent_mutation']
    assert cfg['simulation_seed_offset'] == 300000000 + GROUPS.index(group) * 40000000
    assert read(path / 'design/cnn_recipe.json') == contract['cnn_recipe']
    manifest = read(path / 'design/input_binding.json')
    for name, expected in manifest.items():
        assert sha(Path(name)) == expected, 'Bound input changed: ' + name
    return accepted


def compact_array(spec):
    ids=[]
    for part in spec.split(','):
        if '-' in part:
            lo,hi=map(int,part.split('-'));ids.extend(range(lo,hi+1))
        else:ids.append(int(part))
    ids=sorted(set(ids));out=[];first=last=ids[0]
    for i in ids[1:]:
        if i==last+1:last=i;continue
        out.append(str(first) if first==last else f'{first}-{last}');first=last=i
    out.append(str(first) if first==last else f'{first}-{last}')
    return ','.join(out)


def batch(group, label, mode, array=None, dependency=None, mem=32, hours=12, cpus=1, timeout=21600):
    p = prod(group)
    if mode == 'simulate':
        mem=max(mem,64);timeout=max(timeout,21600)
    scheduling=ROOT/'design/scavenge_policy.json'
    scheduling=read(scheduling) if scheduling.exists() else {}
    scav=bool(scheduling.get('enabled')) and mode in scheduling.get('modes',['simulate'])
    partitions=','.join(scheduling['partitions']) if scav else 'day,ycga'
    long_run = mode == 'simulate' and timeout > 82800
    if long_run:
        adapter = load(ROOT/'software/long_runtime_adapter_20261105.py', 'long_runtime_resources')
        plan = adapter.resource_plan(timeout, mem)
        partitions, hours = plan['partitions'], plan['hours']
    requeue_options='#SBATCH --requeue\n#SBATCH --open-mode=append\n' if scav or long_run else ''
    script = p / 'software' / (label + '.sbatch')
    script.write_text(f'''#!/bin/bash
#SBATCH --job-name=dshic_s001_{group}_refit_{label}
#SBATCH --nice=0
#SBATCH --partition={partitions}
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem={mem}G
#SBATCH --time={hours:02d}:00:00
{requeue_options}set -euo pipefail
export CH4_BASE={BASE}
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS={cpus} PYTHONDONTWRITEBYTECODE=1
export TF_NUM_INTRAOP_THREADS={cpus} TF_NUM_INTEROP_THREADS=1 TF_CPP_MIN_LOG_LEVEL=2
export DSHIC_STANDING_TIMEOUT={timeout}
export DSHIC_MAX_NEW_REPLICATES=0
cd "$CH4_BASE"
{PY} -I -B {ROOT}/software/{NAME} {mode} {group}{' "$SLURM_ARRAY_TASK_ID"' if array else ''}
''')
    command = ['sbatch', '--parsable', '--output=' + str(p / 'logs' / (label + '_%A_%a.out')),
               '--error=' + str(p / 'logs' / (label + '_%A_%a.err'))]
    if array:
        command += ['--array=' + compact_array(array)]
    if dependency:
        command += ['--dependency=afterany:' + dependency]
    job = subprocess.check_output(command + [str(script)], text=True).strip().split(';')[0]
    with (p / 'design/jobs.jsonl').open('a') as out:
        out.write(json.dumps(dict(job=job, mode=mode, label=label, array=array, dependency=dependency)) + '\n')
    return job


def note(group, message):
    write(prod(group) / 'results/current_status.json', dict(group=group, status=message, updated_unix=time.time()))
    documents()


def documents():
    import re
    methods = read(ROOT / 'design/documentation.json')['methods_markdown'].rstrip()
    rows = []
    for group in GROUPS:
        p = prod(group) / 'results/current_status.json'
        state = read(p)['status'] if p.exists() else 'Prepared; submission follows.'
        rows.append('| ' + group + ' | ' + state + ' |')
    status = '\n\n## Current run status\n\n| Group | State |\n|---|---|\n' + '\n'.join(rows) + '\n'
    cleanup = ROOT / 'results/superseded_cleanup_report.json'
    if cleanup.exists():
        c = read(cleanup)
        status += '\nCleanup: ' + c['state'] + '; ' + str(c['files']) + ' files removed; ' + format(c['allocated_bytes_unlinked'] / 2**30, '.3f') + ' GiB of allocated file data unlinked. Active dependency hashes are checked separately.\n'
    marker = '<!-- DIPLOSHIC_SINGLE_CNN_S001_20261101 -->'
    end = '<!-- /DIPLOSHIC_SINGLE_CNN_S001_20261101 -->'
    brief = '## Current diPloSHIC configuration\n\nAll six groups use their own moments demography, log-uniform s=0.001–0.1 and one earlier-recipe CNN. Coastal ancestral uses1,500fresh replacement held-out histories;other five groups retain their existing1,500previously inspected panels. Extra2,500test simulations remain disabled. Full methods,parameters,citations and limitations are in [09_hard_soft_sweep_test.md](09_hard_soft_sweep_test.md). Groups without a completion record are still processing.\n'
    with (ROOT / '.methods.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        (ROOT / 'README.md').write_text(methods + status)
        (BASE / '09_hard_soft_sweep_test.md').write_text(methods + status)
        for name in ['20_current_chapter_results_summary.md', '21_progress_report_analysis_inventory.md']:
            path = BASE / name
            previous = path.read_text()
            tags = re.findall(r'<!-- ([A-Za-z0-9_]*DIPLOSHIC[A-Za-z0-9_]*) -->', previous)
            for tag in set(tags):
                if 'DISCOAL' in tag:
                    continue
                previous = re.sub(r'<!-- ' + re.escape(tag) + r' -->.*?<!-- /' + re.escape(tag) + r' -->\s*', '', previous, flags=re.S)
            path.write_text(marker + '\n' + brief + status + end + '\n\n' + previous.lstrip())




def helper(group):
    module = load(ROOT / 'software/947_diploshic_cnn_recipe_comparison.py', 's001_single_cnn')
    module.GROUP = group
    module.PRIMARY = module.ROOT = prod(group)
    module.CONTROL = control()
    module.verify = lambda: guard(prod(group))
    return module


def predict(group, x):
    return helper(group).old_predict(1, x)


def fingerprint(group):
    p = prod(group)
    paths = [p / 'design/contract.json', p / 'results/frozen_classifier.json']
    paths += [p / 'models/old_recipe_01' / n for n in ['model.json', 'model.weights.h5', 'preprocessing.json']]
    for task in read(SOURCE / 'groups' / group / 'design/chromosomes.json'):
        paths += [SOURCE / 'groups' / group / 'features' / task['chrom'] / n for n in ['features.npz', 'coordinates.json']]
    return hashlib.sha256(''.join(str(p) + ':' + sha(p) for p in paths).encode()).hexdigest()


def empirical(group):
    module = load(ROOT / 'software/946_diploshic_parallel_empirical.py', 's001_parallel_empirical')
    module.controller = control
    module.fingerprint = fingerprint
    module.run(group)
    note(group, 'Single-CNN empirical predictions complete; independent validation is pending.')


def reuse(group, tasks):
    p = prod(group)
    if (p / 'results/reference_reuse_audit.json').exists():
        return  # Never overwrite progress after a partially submitted launch.
    source = SOURCE / 'groups' / group / 'production'
    available = {}
    if (source / 'results/actual_reference_execution_validation.json').exists():
        assert read(source / 'results/actual_reference_execution_validation.json')['state'] == 'complete'
        old_cfg,new_cfg=read(source/'design/contract.json'),read(p/'design/contract.json')
        for key in ['background','sample_diploids','mutation_rate_uniform','region_bp','target_bp',
                    'target_subwindow','standing_f0_uniform','fixation_age_generations_uniform']:
            assert old_cfg[key]==new_cfg[key], 'Reuse background changed: '+key
        assert (source/'design/mask_donors.json').read_bytes()==(p/'design/mask_donors.json').read_bytes()
        for directory in (source / 'runs').glob('case_*'):
            old = read(directory / 'completion.json')
            assert old['state'] == 'complete'
            for row in old['rows']:
                assert row['state'] == 'complete'
                if row['mechanism'] == 'neutral' or .001 <= row['s'] <= .1:
                    available.setdefault((row['role'],row['mechanism']),[]).append(row)
    slots = {}
    for role, count in list(COUNTS.items())[:3]:
        for mech in MECHS:
            old = sorted(available.get((role,mech),[]),key=lambda r:r['replicate'])
            free = list(range(count))
            assert len(old) <= count
            for row in old:
                if mech.startswith('linked'):
                    candidate = next(k for k in free if k % 10 == row['replicate'] % 10)
                else:
                    candidate = free[0]
                free.remove(candidate)
                slots[(role,mech,candidate)] = dict(row, replicate=candidate,
                    source_replicate=row['replicate'], source_production=str(source),
                    retained_by_declared_selection_prior=True, original_parameters_features_and_seed_retained=True)
    retained = 0
    for task in tasks:
        rows = [slots[(task['role'],task['mechanism'],k)] for k in task['replicates'] if (task['role'],task['mechanism'],k) in slots]
        if not rows:
            continue
        directory = p / 'runs' / f"case_{task['task_id']:04d}"
        write(directory / 'progress.json', rows)
        if len(rows) == task['count']:
            write(directory / 'completion.json', dict(state='complete',task=task,rows=rows))
        retained += len(rows)
    write(p / 'results/reference_reuse_audit.json', dict(retained_histories=retained,
        new_reference_histories=15000-retained, reused_by_biological_support_only=True,
        source_reference_complete_before_conditioning=True if available else None,
        no_failed_draw_filtering=True, no_classifier_score_filtering=True,
        source_role_and_linked_bin_preserved=True, fresh_final_histories=2500))


def launch(group):
    p = prod(group)
    submission = p / 'design/reference_submission.json'
    status = read(submission) if submission.exists() else dict(state='submitting',buckets={})
    if status.get('state') == 'submitted':
        return
    c = control();c.guard(p)
    tasks = c.tasks_for(group, ['train','early_stop','model_selection'])
    c.validate_tasks(group,tasks,['train','early_stop','model_selection'])
    write(p / 'design/reference_tasks.json',tasks)
    reuse(group,tasks)
    jobs = []
    for mem in [32,64,128]:
        if str(mem) in status['buckets']:
            jobs.append(status['buckets'][str(mem)])
            continue
        ids = [t['task_id'] for t in tasks if t['memory_GB'] == mem and not (p/'runs'/f"case_{t['task_id']:04d}"/'completion.json').exists()]
        if ids:
            job=batch(group,f'reference_{mem}G','simulate',array=','.join(map(str,ids)),mem=mem,hours=24)
            jobs.append(job);status['buckets'][str(mem)]=job;write(submission,status)
    report = batch(group,'reference_report','reference_report',dependency=':'.join(jobs) if jobs else None,mem=12)
    write(submission,dict(status,state='submitted',simulation=jobs,report=report,reference_histories=15000))
    audit = read(p / 'results/reference_reuse_audit.json')
    note(group,f'Reference simulations submitted;{audit["retained_histories"]}completed eligible histories reused and{audit["new_reference_histories"]}new histories prescribed. Single-CNN training,new tests and prediction follow automatically.')


def reference_report(group):
    c = control();m = c.module(group)
    if not m.collect():
        return
    load(ROOT/'software/neutral_diagnostics.py','refit_neutral_diagnostics').run(prod(group))
    write(prod(group)/'results/actual_reference_execution_validation.json',dict(state='complete',group=group,
        independent_histories=15000,mechanisms=MECHS,all_s_values_in_declared_support=True))
    # Inspect actual simulated outputs rather than only the configuration.
    for role in list(COUNTS)[:3]:
        _, y, metadata = m.library(role,'05')
        assert np.array_equal(np.bincount(y),np.full(5,COUNTS[role]))
        assert all(r['s']==0 if r['true_class']=='neutral' else .001<=r['s']<=.1 for r in metadata)
    submission = prod(group)/'design/training_submission.json'
    if not submission.exists():
        a=batch(group,'single_cnn_train','train',mem=8,cpus=4,hours=4)
        b=batch(group,'single_cnn_freeze','freeze',dependency=a,mem=8,cpus=4,hours=2)
        write(submission,dict(training=a,freeze=b,classifiers=1))
        note(group,'All15,000reference histories complete;one earlier-recipe CNN is training.')


def freeze(group):
    p=prod(group);c=control();c.guard(p)
    if not (p/'models/old_recipe_01/complete.json').exists():
        recovery=p/'design/training_recovery.json'
        if recovery.exists():
            raise RuntimeError('Unresolved single-CNN technical training failure')
        a=batch(group,'single_cnn_train_recovery','train',mem=16,cpus=4,hours=12)
        b=batch(group,'single_cnn_freeze_recovery','freeze',dependency=a,mem=12,cpus=4)
        write(recovery,dict(training=a,freeze=b))
        return
    if heldout_only():
        if not (p/'results/frozen_classifier.json').exists():
            x,y,_=c.module(group).library('model_selection','05')
            probability=predict(group,x)
            write(p/'results/frozen_classifier.json',dict(kind='single_cnn',seed=20261031,
                model_directory=str(p/'models/old_recipe_01'),weights_sha256=sha(p/'models/old_recipe_01/model.weights.h5'),
                model_selection_metrics=c.module(group).metrics(y,probability),selected_by_user_before_new_reference=True,
                empirical_class_fractions_used_to_retune=False))
        submission=p/'design/heldout1500_submission.json'
        if not submission.exists():
            dep=None
            if not (p/'results/frozen_empirical_probabilities.npz').exists():
                dep=c.start_empirical_parallel(group)
            job=batch(group,'heldout1500_report','evaluation_report',dependency=dep,mem=12,cpus=4,hours=4)
            write(submission,dict(report=job,evaluation_role='model_selection',histories=1500,
                                 additional_test_simulations=False,empirical_dependency=dep))
            note(group,'Single CNN frozen;reporting the existing1,500held-out simulations and empirical predictions. Extra2,500test simulations disabled by user.')
        return
    if (p/'design/final_submission.json').exists():
        return
    x,y,_=c.module(group).library('model_selection','05')
    probability=predict(group,x)
    write(p/'results/frozen_classifier.json',dict(kind='single_cnn',seed=20261031,
        model_directory=str(p/'models/old_recipe_01'),weights_sha256=sha(p/'models/old_recipe_01/model.weights.h5'),
        model_selection_metrics=c.module(group).metrics(y,probability),selected_by_user_before_new_reference=True,
        empirical_class_fractions_used_to_retune=False))
    empirical_job=c.start_empirical_parallel(group)
    tasks=c.tasks_for(group,['final_test']);c.validate_tasks(group,tasks,['final_test'])
    write(p/'design/final_tasks.json',tasks)
    jobs=[]
    for mem in [32,64,128]:
        ids=[t['task_id'] for t in tasks if t['memory_GB']==mem]
        if ids:jobs.append(batch(group,f'final_{mem}G','simulate_final',array=','.join(map(str,ids)),mem=mem,hours=24))
    report=batch(group,'final_report','final_report',dependency=':'.join(jobs),mem=16,cpus=4)
    write(p/'design/final_submission.json',dict(simulation=jobs,report=report,empirical_parallel=empirical_job,
        independent_histories=2500,single_classifier=True))
    note(group,'Single CNN frozen;empirical prediction and2,500fresh independent test histories are running in parallel.')


def prepare_group(group, submit=True):
    p=prod(group)
    if (p/'design/contract.json').exists():
        guard(p)
        if submit:launch(group)
        return
    for name in ['design','software','logs','results','runs','final_runs','models','libraries']:
        (p/name).mkdir(parents=True,exist_ok=True)
    northern=SOURCE/'groups/north_der_node968/production'
    own=SOURCE/'groups'/group
    cfg=read(northern/'design/contract.json')
    accepted=read(own/'results/neutral_validation.json')
    assert accepted['state']=='accepted_literature_approximation' and accepted['pi_SFS_gate_passed']
    bg=accepted['proposed_primary']['setting'];profile=read(own/'design/group_profile.json')
    cfg.update(group=group,background=bg,sample_diploids=profile['n_diploid'],s_log_uniform=[.001,.1],
        native_acceptance_path=str(own/'results/neutral_validation.json'),
        fixation_age_generations_uniform=[0,.004*bg['history']['reference_diploid_Ne']],
        simulation_seed_offset=300000000+GROUPS.index(group)*40000000,selection_prior_branch=BRANCH,
        prior_change_authorization='User explicitly selected log-uniform s0.001..0.1,earlier single CNN,and all six own-group analyses',
        parent_northern_contract=str(northern/'design/contract.json'))
    write(p/'design/contract.json',cfg);write(p/'design/background.json',bg)
    write(p/'design/cnn_recipe.json',read(ROOT/'design/contract.json')['cnn_recipe'])
    shutil.copy2(own/'design/mask_donors.json',p/'design/mask_donors.json')
    for name in ['873_diploshic_improvement_simulations.py','874_diploshic_improvement_train.py','937_diploshic_classifier_refinement.py']:
        shutil.copy2(northern/'software'/name,p/'software'/name)
    shutil.copy2(own/'software/941_diploshic_literature_features.py',p/'software/922_diploshic_diversity_refinement.py')
    code=(northern/'software/924_diploshic_standing_reference.py').read_text()
    before='s = float(10**(-4+3*u[1])) if selected else 0.'
    assert code.count(before)==1
    code=code.replace(before,"s_bounds = np.log10(cfg['s_log_uniform'])\n        s = float(10**(s_bounds[0]+(s_bounds[1]-s_bounds[0])*u[1])) if selected else 0.")
    (p/'software/924_diploshic_standing_reference.py').write_text(code)
    manifest=read(northern/'design/implementation_sha256.json')
    manifest['guarded_software']={name:sha(p/'software'/name) for name in manifest['guarded_software']}
    write(p/'design/implementation_sha256.json',manifest)
    bindings=[own/'results/neutral_validation.json',own/'design/group_profile.json',own/'design/mask_donors.json',
              ROOT/'design/contract.json']+list((ROOT/'software').glob('*.py'))
    for task in read(own/'design/chromosomes.json'):
        bindings += [own/'features'/task['chrom']/n for n in ['features.npz','coordinates.json']]
    for donor in read(own/'design/mask_donors.json'):
        bindings.append(Path(donor['path']))
    write(p/'design/input_binding.json',{str(path):sha(path) for path in set(bindings)})
    c=control();c.compatibility(group,feature_only=True)
    evidence=c.verify_shared_native_program(group)
    write(p/'results/selection_compatibility.json',dict(evidence,settings_sha256=c.digest(bg),
        validation_basis='shared_native_program_and_actual_reference_outputs',
        source_record=str(SOURCE/'groups/north_der_node968/production_cap3_archive/results/selection_compatibility.json'),
        scope='Reused unchanged executable/constructor evidence;group-specific static and feature parity checks;actual outputs validated inside references. No standalone sweep test.'))
    guard(p)
    if submit:launch(group)


def prepare():
    if not (ROOT/'design/documentation.json').exists():
        # Seed a fresh preparation from the maintained human-readable methods.
        # Existing active runs retain their already prepared documentation.
        methods=(BASE/'09_hard_soft_sweep_test.md').read_text().split('\n## Current run status\n',1)[0]
        write(ROOT/'design/documentation.json',dict(methods_markdown=methods))
    if not (ROOT/'design/contract.json').exists():
        for name in ['design','software','groups','results']:(ROOT/name).mkdir(parents=True,exist_ok=True)
        write(ROOT/'design/contract.json',dict(groups=GROUPS,s_log_uniform=[.001,.1],counts_per_class=COUNTS,
            generation_years=1,source_literature_contract=str(SOURCE/'design/contract.json'),
            cnn_recipe=dict(kind='single',architecture='original_installed_diPloSHIC',scale='global',
                learning_rate=.001,max_epochs=40,monitor='val_loss',patience=5,min_delta=.001,
                batch_size=32,horizontal_reflection=True,training_only_imputation=True,seed=20261031),
            release_all_six_groups=True,old_benchmarks_preserved=False,
            user_authorization='Follow northern-derived settings with earlier single CNN and s0.001..0.1 for all six groups;intended current paper configuration',
            new_reference_choice_after_older_empirical_and_development_inspection=True))
        for name in [NAME,'943_diploshic_literature_training.py','947_diploshic_cnn_recipe_comparison.py','946_diploshic_parallel_empirical.py']:
            code=(BASE/'scripts'/name).read_text()
            if name=='946_diploshic_parallel_empirical.py':code=code.replace('frozen_ensemble.json','frozen_classifier.json')
            (ROOT/'software'/name).write_text(code)
    for group in GROUPS:prepare_group(group,submit=False)
    # Static checks on the ACTUAL staged sampler; no additional simulation suite.
    original=(SOURCE/'groups/north_der_node968/production/software/924_diploshic_standing_reference.py').read_text()
    replacement="s_bounds = np.log10(cfg['s_log_uniform'])\n        s = float(10**(s_bounds[0]+(s_bounds[1]-s_bounds[0])*u[1])) if selected else 0."
    for group in GROUPS:
        staged=(prod(group)/'software/924_diploshic_standing_reference.py').read_text()
        assert staged.count(replacement)==1
        assert staged.replace(replacement,'s = float(10**(-4+3*u[1])) if selected else 0.')==original
        compile(staged,str(prod(group)/'software/924_diploshic_standing_reference.py'),'exec')
    quantiles=(np.arange(10000)+.5)/10000
    selection=10**(-3+2*quantiles)
    assert selection.min()>=.001 and selection.max()<=.1
    assert abs(np.mean(np.log10(selection))+2)<1e-12
    write(ROOT/'results/staged_parameter_QA.json',dict(passed=True,groups=GROUPS,
        sampler_only_change='Use the frozen s_log_uniform bounds instead of hardcoded1e-4..0.1',
        s_min=float(selection.min()),s_max=float(selection.max()),
        all_own_group_neutral_bindings_and_feature_parity_checks_passed=True,no_sweep_smoke_jobs=True))
    if '--stage-only' not in sys.argv:
        for group in GROUPS:launch(group)
    write(ROOT/'design/all_groups_prepared.json',dict(state='staged' if '--stage-only' in sys.argv else 'submitted',
        groups=GROUPS,new_s_log_uniform=[.001,.1],single_cnn=True))
    documents()


if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='prepare':prepare()
    else:
        group=sys.argv[2]
        if mode in ['simulate','simulate_final']:
            if mode=='simulate_final' and heldout_only():
                print('Extra final-test simulation disabled by user;no work started.')
            else:
                event=dict(time=time.time(),group=group,mode=mode,task=int(sys.argv[3]),
                    job_id=os.environ.get('SLURM_JOB_ID'),array_job_id=os.environ.get('SLURM_ARRAY_JOB_ID'),
                    restart_count=int(os.environ.get('SLURM_RESTART_COUNT','0')),
                    partition=os.environ.get('SLURM_JOB_PARTITION'),node=os.environ.get('SLURMD_NODENAME'))
                with (prod(group)/'design/simulation_launches.jsonl').open('a') as log:
                    fcntl.flock(log,fcntl.LOCK_EX);log.write(json.dumps(event)+'\n')
                control().module(group).simulate(int(sys.argv[3]),final=mode=='simulate_final')
        elif mode=='train':
            guard(prod(group));assert (prod(group)/'results/actual_reference_execution_validation.json').exists()
            helper(group).train(1)
        elif mode in ['reference_report','freeze','empirical']:
            globals()[mode](group)
        elif mode in ['final_report','evaluation_report']:
            if heldout_only():
                report=load(ROOT/'software/956_diploshic_heldout_evaluation.py','heldout_report')
                report.run(group)
            else:control().final_report(group)
        elif mode=='guard':
            guard(prod(group));print('Guard passed:',group)
        else:raise ValueError(mode)
