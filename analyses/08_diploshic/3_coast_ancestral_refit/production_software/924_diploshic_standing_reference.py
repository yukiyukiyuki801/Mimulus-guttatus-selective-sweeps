#!/usr/bin/env python3
"""Published standing-variation references, nested training sizes, fresh tests.

Keep the accepted northern derived moments background fixed. Compare f0 up
to 5% and 20% with shared hard/neutral controls and independent genealogies.
Slurm continuations recover the same draws before training or reporting.
"""
import csv
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

BASE = Path(os.environ.get('CH4_BASE', Path.cwd())).resolve()
ROOT = BASE/'selection_scans/diploshic_standing_reference_20261030'
PREV = BASE/'selection_scans/diploshic_matched_background_calibration_20261028/diversity_refinement_20261029'
OLD = BASE/'selection_scans/diploshic_improvement_20261026'
DPY = BASE/'tools/diploshic_env/bin/python'
NAME = '924_diploshic_standing_reference.py'
GROUP = 'north_der_node968'
CLASSES = ['hard', 'neutral', 'soft', 'linkedSoft', 'linkedHard']
MECHS = ['neutral', 'hard', 'linkedHard', 'standing05', 'linkedStanding05', 'standing20', 'linkedStanding20']
ROLES = ['train', 'early_stop', 'model_selection', 'final_test']
COUNTS = dict(train=2700, early_stop=300, model_selection=300, final_test=500)


def read(p):
    return json.loads(p.read_text())


def write(p, value):
    p.parent.mkdir(parents=True, exist_ok=True)
    q = p.with_suffix(p.suffix+'.tmp')
    q.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')
    q.replace(p)


def table(p, rows):
    if not rows:
        return
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open('w') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def helpers():
    feature = load('standing_features', ROOT/'software/922_diploshic_diversity_refinement.py')
    sim = load('standing_simulator', ROOT/'software/873_diploshic_improvement_simulations.py')
    return feature, sim


def cnn():
    return load('standing_cnn', ROOT/'software/874_diploshic_improvement_train.py')


def batch(name, mode, array=None, dependency=None, mem=64, hours=6, cpus=1, timeout=1800):
    guard = ROOT/'software/929_diploshic_background_guard.py'
    if guard.exists() and mode in ['simulate','simulate_final','reference_report','train','select','final_report']:
        load('validated_background_guard',guard).validate_run(ROOT)
    path = ROOT/'software'/(name+'.sbatch')
    arg = ' "$SLURM_ARRAY_TASK_ID"' if array else ''
    path.write_text(f'''#!/bin/bash
#SBATCH --job-name=dshic_stand_{name}
#SBATCH --partition=day,ycga
#SBATCH --time={hours:02d}:00:00
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem={mem}G
set -euo pipefail
export CH4_BASE={BASE}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS={cpus} MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export DSHIC_STANDING_TIMEOUT={timeout} TF_NUM_INTRAOP_THREADS={cpus} TF_NUM_INTEROP_THREADS=1 TF_CPP_MIN_LOG_LEVEL=2
cd "$CH4_BASE"
{DPY} -I -B {ROOT}/software/{NAME} {mode}{arg}
''')
    cmd = ['sbatch', '--parsable', '--output='+str(ROOT/'logs'/(name+'_%A_%a.out')),
           '--error='+str(ROOT/'logs'/(name+'_%A_%a.err'))]
    if array:
        cmd.append('--array='+array)
    if dependency:
        cmd.append('--dependency=afterany:'+dependency)
    job = subprocess.check_output(cmd+[str(path)], text=True).strip().split(';')[0]
    with (ROOT/'design/jobs.jsonl').open('a') as f:
        f.write(json.dumps(dict(job=job, name=name, array=array, dependency=dependency))+'\n')
    return job


def tasks_for(roles):
    tasks = []
    for role in roles:
        for mech in MECHS:
            for first in range(0, COUNTS[role], 20):
                tasks.append(dict(task_id=len(tasks)+1, role=role, mechanism=mech,
                                  first=first, count=min(20, COUNTS[role]-first)))
    return tasks


def prepare():
    assert not (ROOT/'design/contract.json').exists(), 'Already prepared; use resume/report modes'
    for d in ['design', 'software', 'logs', 'runs', 'final_runs', 'models', 'results', 'libraries']:
        (ROOT/d).mkdir(parents=True, exist_ok=True)
    shutil.copy2(__file__, ROOT/'software'/NAME)
    for name, source in [('922_diploshic_diversity_refinement.py', PREV/'software'),
                         ('873_diploshic_improvement_simulations.py', OLD/'software'),
                         ('874_diploshic_improvement_train.py', OLD/'software')]:
        shutil.copy2(source/name, ROOT/'software'/name)
    choice = read(PREV/'results/classifier_selection.json')
    background = next(x for x in read(PREV/'design/classifier_backgrounds.json') if x['background_id'] == choice['winner'])
    write(ROOT/'design/background.json', background)
    records = [x for x in read(PREV/'design/mask_donors.json') if x['group'] == GROUP and Path(x['path']).exists()]
    assert all(any(x['role'] == role for x in records) for role in ROLES)
    write(ROOT/'design/mask_donors.json', records)
    present_Ne = background['history']['reference_diploid_Ne']
    models = [dict(model_id=i+1, band=band, train_per_class=n)
              for i, (band, n) in enumerate((b, n) for b in ['05', '20'] for n in [800, 2700])]
    write(ROOT/'design/models.json', models)
    write(ROOT/'design/contract.json', dict(
        group=GROUP, background=background, mutation_rate=1.5e-8, generation_years=1,
        region_bp=550000, target_bp=50000, target_subwindow=5, sample_diploids=28,
        s_log_uniform=[1e-4, .1], standing_f0_uniform=dict(band05=[1e-8, .05], band20=[1e-8, .2]),
        f0_lower_bound_note='Positive numerical lower endpoint1e-8 approximates published U(0,fmax); no minimum observed-frequency filter',
        fixation_age_generations_uniform=[0, .004*present_Ne], recurrent_mutation=False,
        selected_position='Uniform within central50kb for central sweeps; uniform across10flanking subwindows for linked sweeps',
        counts_per_class=COUNTS, independent_simulated_regions=26600, development_regions=23100, final_regions=3500,
        models=models, paired_nuisance_quantiles=True, shared_controls=['neutral', 'hard', 'linkedHard'],
        common_panel='Balanced5classes; soft and linkedSoft each half05/half20; shared controls counted once',
        roles='Distinct simulation seeds and disjoint physical mask partitions for training, early stopping, model selection and final test',
        final_masks='Previously extracted donor masks reused; final simulated genealogies are fresh and generated only after model selection',
        early_stopping='Original architecture, max40epochs, val_accuracy patience5/min_delta0.001; training-only feature scaling',
        selection_rule='Common development-panel balanced accuracy, macroF1 tie-break; record all4models plus frozen previous mixed-mechanism classifier',
        binary_AUC='P(hard)+P(soft), true hard/soft positives versus true neutral negatives, excluding linked classes',
        features='Existing shared simple-biallelic-SNP132features; ZnS meanR_squared over distinct pairs',
        demography_scope='Canonical single-population selected histories; locality structure tested separately on existing structured-neutral simulations',
        simulation_failures='Retry identical parameters/seeds with more memory/time; never discard difficult draws or redraw successful-only parameters',
        frozen_background=True, empirical_labels_replaced=False,
        citations=['https://doi.org/10.1093/molbev/msag068', 'https://github.com/SchriderLab/Detecting_Selection_Aedes_Aegypti_2026',
                   'https://pmc.ncbi.nlm.nih.gov/articles/PMC5982824/']))
    write(ROOT/'design/software_sha256.json', {str(p): hashlib.sha256(p.read_bytes()).hexdigest()
          for p in list((ROOT/'software').glob('*.py'))+[OLD/'software/discoal_source/discoal']})
    write(ROOT/'design/reference_tasks.json', tasks_for(ROLES[:3]))
    write(ROOT/'design/final_tasks.json', tasks_for(['final_test']))
    qa()
    note('Prepared; independent standing-only references ready to submit.')


def qa():
    tasks = read(ROOT/'design/reference_tasks.json')+read(ROOT/'design/final_tasks.json')
    assert sum(t['count'] for t in tasks) == 26600
    identities = set()
    for t in tasks:
        for k in t.get('replicates', range(t['first'], t['first']+t['count'])):
            identity = (t['role'], t['mechanism'], k)
            assert identity not in identities
            identities.add(identity)
    donors = read(ROOT/'design/mask_donors.json')
    for a in donors:
        for b in donors:
            if a['role'] != b['role'] and a['chrom'] == b['chrom']:
                assert a['end0'] <= b['start0'] or b['end0'] <= a['start0']
    _, sim = helpers()
    bg = read(ROOT/'design/background.json')
    h = bg['history']; N = h['reference_diploid_Ne']
    for f0 in [1e-8, .05, .2]:
        cmd = sim.command(h, 28, 550000, 1.5e-8, bg['r_mean'], .01, 0, .5, f0, 0, trajectory_N=N)
        assert '-f' in cmd and '-uA' not in cmd
    write(ROOT/'results/design_qa.json', dict(state='complete', unique_draws=len(identities),
        donor_roles_nonoverlapping=True, standing_command_verified=True,
        reused_feature_parity=read(PREV/'results/feature_parity.json')))


def launch():
    p = ROOT/'design/submission.json'
    if p.exists():
        return
    tasks = read(ROOT/'design/reference_tasks.json')
    a = batch('reference', 'simulate', array=f'1-{len(tasks)}')
    b = batch('reference_report', 'reference_report', dependency=a, mem=12, hours=2)
    write(p, dict(reference=a, report=b, development_regions=23100, array_tasks=len(tasks)))
    note(f'Standing-only development references submitted:23,100 independent regions in{len(tasks)}tasks; training, selection and fresh final tests continue automatically.')


def task_paths(final):
    return (ROOT/'design'/('final_tasks.json' if final else 'reference_tasks.json'),
            ROOT/('final_runs' if final else 'runs'))


def simulate(i, final=False):
    guard = ROOT/'software/929_diploshic_background_guard.py'
    if guard.exists():
        load('validated_background_guard',guard).validate_run(ROOT)
    from scipy.special import ndtri
    manifest, root = task_paths(final)
    t = read(manifest)[i-1]
    d = root/f'case_{i:04d}'; d.mkdir(exist_ok=True)
    complete = d/'completion.json'
    if complete.exists() and read(complete)['state'] == 'complete':
        return
    saved = {}
    for p in [complete, d/'progress.json']:
        if p.exists():
            old = read(p); old = old['rows'] if isinstance(old, dict) else old
            saved.update({x['replicate']: x for x in old if x['state'] == 'complete'})
    feature, sim = helpers(); sim.L = 550000
    bg = read(ROOT/'design/background.json'); h = bg['history']; N = h['reference_diploid_Ne']
    cfg = read(ROOT/'design/contract.json')
    pool = [x for x in read(ROOT/'design/mask_donors.json') if x['role'] == t['role']]
    with np.load(pool[0]['path']) as z:
        n = len(z['sample_names'])
    assert n == cfg['sample_diploids']
    roleid = ROLES.index(t['role']); mi = MECHS.index(t['mechanism'])
    quantile_mech = {'standing20': 'standing05', 'linkedStanding20': 'linkedStanding05'}.get(t['mechanism'], t['mechanism'])
    rows = []
    for k in t.get('replicates', range(t['first'], t['first']+t['count'])):
        if k in saved:
            rows.append(saved[k]); continue
        offset = cfg.get('simulation_seed_offset', 0)
        u = np.random.default_rng(offset+630000000+roleid*10000000+MECHS.index(quantile_mech)*1000000+k).uniform(size=8)
        rate = feature.rate_from_quantile(u[0], bg)
        if bg.get('r_truncation'):
            distribution = load('bounded_recombination', ROOT/'software/934_diploshic_recombination_distribution.py')
            rate = distribution.rate_from_quantile(u[0], bg)
        selected = t['mechanism'] != 'neutral'
        standing = 'Standing' in t['mechanism'] or t['mechanism'].startswith('standing')
        s_bounds = np.log10(cfg['s_log_uniform'])
        s = float(10**(s_bounds[0]+(s_bounds[1]-s_bounds[0])*u[1])) if selected else 0.
        age = float(cfg['fixation_age_generations_uniform'][1]*u[2]) if selected else 0.
        maximum = .05 if t['mechanism'].endswith('05') else .2
        f0 = float(1e-8+(maximum-1e-8)*u[3]) if standing else 0.
        sub = k % 10 if cfg.get('stratify_linked_positions', False) else int(u[4]*10)
        sub += sub >= 5
        x = float((sub+u[5])/11 if t['mechanism'].startswith('linked') else (5+u[5])/11)
        donor = pool[min(int(u[6]*len(pool)), len(pool)-1)]
        with np.load(donor['path']) as z:
            mask = np.unpackbits(z['callable_mask_packed'])[:550000].astype(bool)
            eg = z['genotypes']
        bounds = cfg.get('mutation_rate_uniform', [cfg['mutation_rate'], cfg['mutation_rate']])
        mu = float(bounds[0]+u[7]*(bounds[1]-bounds[0]))
        seed = offset+730000000+roleid*10000000+mi*1000000+k
        stem = d/f'rep_{k:04d}'; p = stem.with_suffix('.json')
        result = read(p) if p.exists() else {}
        if not (result.get('state') == 'complete' and stem.with_suffix('.ms').exists()):
            cmd = sim.command(h, n, 550000, mu, rate, s, age/(4*N), x, f0, 0, trajectory_N=N)
            result = sim.execute(cmd, stem, seed, int(os.environ.get('DSHIC_STANDING_TIMEOUT', '1800')))
            # A rare deterministic trajectory-index failure is distinct from
            # allele loss or an invalid biological draw. Refine only numerical
            # resolution, retaining all biological parameters and RNG seeds.
            attempts = []
            for resolution in cfg.get('trajectory_step_error_refinements', []):
                if not (result['state'] == 'simulator_error' and 'trajectory step' in result.get('stderr', '') and 'exceeds total steps' in result.get('stderr', '') and '-i' in cmd):
                    break
                previous_i = cmd[cmd.index('-i')+1]
                write(d/'numerical_recovery'/f'rep_{k:04d}_i{previous_i}.json', result)
                attempts.append(dict(i=int(previous_i),state=result['state'],seconds=result['seconds'],stderr=result.get('stderr','')))
                cmd[cmd.index('-i')+1] = str(resolution)
                result = sim.execute(cmd, stem, seed, int(os.environ.get('DSHIC_STANDING_TIMEOUT', '1800')))
            if attempts:
                result['numerical_trajectory_recovery'] = attempts
                result['biological_parameters_and_seed_unchanged'] = True
                write(p, result)
        truth = 'linkedSoft' if t['mechanism'].startswith('linkedStanding') else 'soft' if standing else t['mechanism']
        row = dict(replicate=k, state=result['state'], seed=seed, role=t['role'], mechanism=t['mechanism'],
                   true_class=truth, mu=mu, r=rate, s=s, fixation_generations=age, tau_4N=age/(4*N), f0=f0, uA=0,
                   selected_position_fraction=x, mask_bank_id=donor['task_id'], seconds=result['seconds'])
        if result.get('numerical_trajectory_recovery'):
            row['numerical_trajectory_recovery'] = result['numerical_trajectory_recovery']
            row['numerical_trajectory_i'] = int(result['command'][result['command'].index('-i')+1])
        if result['state'] == 'complete':
            pp, hh = sim.parse_ms(stem.with_suffix('.ms'), n)
            keep = mask[pp]; pp = pp[keep]; g = hh[keep].reshape(-1, n, 2)
            g[(eg[np.arange(len(g)) % len(eg)] < 0).any(2)] = -1
            pp, g, mask = feature.filter_observations(pp, g, mask)
            if cfg.get('record_neutral_summaries') and not selected:
                ac0 = (g == 0).sum((1, 2)); ac1 = (g == 1).sum((1, 2)); called = ac0+ac1
                div = np.divide(2.*ac0*ac1, called*(called-1), out=np.zeros(len(g)), where=called>1)
                called_diploids = (g >= 0).all(2)
                heterozygotes = (g[:, :, 0] != g[:, :, 1]) & called_diploids
                heterozygosity = np.divide(heterozygotes.sum(1), called_diploids.sum(1), out=np.zeros(len(g)), where=called_diploids.sum(1)>0)
                row['neutral_pi_per_callable_bp'] = float(div.sum()/mask.sum())
                row['neutral_heterozygosity_per_callable_bp'] = float(heterozygosity.sum()/mask.sum())
            values = feature.vector(pp, g, mask)
            assert len(values) == 132
            row['nonfinite_features'] = int((~np.isfinite(values)).sum())
            row['features'] = [float(x) if np.isfinite(x) else None for x in values]
            row['actual_min_callable_fraction'] = float(mask.reshape(11, 50000).mean(1).min())
        rows.append(row)
        durable = dict(saved); durable.update({a['replicate']: a for a in rows})
        write(d/'progress.json', [durable[j] for j in sorted(durable)])
        if result['state'] == 'complete':
            stem.with_suffix('.ms').unlink(missing_ok=True)
    write(complete, dict(state='complete' if all(x['state'] == 'complete' for x in rows) else 'incomplete', task=t, rows=rows))


def simulate_final(i):
    simulate(i, True)


def collect(final=False):
    manifest, root = task_paths(final); tasks = read(manifest); missing = []
    for t in tasks:
        p = root/f"case_{t['task_id']:04d}"/'completion.json'
        if not p.exists() or read(p)['state'] != 'complete':
            missing.append(t['task_id'])
    if missing:
        prefix = 'final' if final else 'reference'
        for mem, timeout in [(128, 7200), (256, 21600), (512, 43200)]:
            p = ROOT/'design'/f'{prefix}_recovery_{mem}.json'
            if p.exists():
                continue
            a = batch(prefix+f'_recovery_{mem}', 'simulate_final' if final else 'simulate',
                      array=','.join(map(str, missing)), mem=mem, hours=24, timeout=timeout)
            b = batch(prefix+f'_report_{mem}', 'final_report' if final else 'reference_report',
                      dependency=a, mem=16, hours=3)
            write(p, dict(simulation=a, report=b, tasks=missing, same_seeds_and_parameters=True))
            note(f'{prefix}: retrying{len(missing)}technical tasks with{mem}GB and longer time; no parameter redraws.')
            return False
        write(ROOT/'results'/('unresolved_'+prefix+'.json'), dict(tasks=missing, state='incomplete'))
        note(f'{prefix} has unresolved technical tasks; classification is not reported on a success-only subset.')
        return False
    for role in (['final_test'] if final else ROLES[:3]):
        for mech in MECHS:
            rows = []
            for t in tasks:
                if t['role'] == role and t['mechanism'] == mech:
                    rows += read(root/f"case_{t['task_id']:04d}"/'completion.json')['rows']
            rows.sort(key=lambda x: x['replicate'])
            assert len(rows) == COUNTS[role]
            p = ROOT/'libraries'/role; p.mkdir(exist_ok=True)
            np.savez_compressed(p/(mech+'.npz'), features=np.asarray([x['features'] for x in rows], np.float32))
            write(p/(mech+'.json'), [{k: v for k, v in x.items() if k != 'features'} for x in rows])
    return True


def library(role, band='05', limit=None, common=False):
    xx = []; yy = []; meta = []
    for label in CLASSES:
        mechanisms = (['standing05', 'standing20'] if label == 'soft' else ['linkedStanding05', 'linkedStanding20']) if common and label in ['soft', 'linkedSoft'] else [dict(soft='standing'+band, linkedSoft='linkedStanding'+band).get(label, label)]
        for mech in mechanisms:
            p = ROOT/'libraries'/role
            with np.load(p/(mech+'.npz')) as z:
                x = z['features']
            mm = read(p/(mech+'.json'))
            take = len(x) if limit is None else min(len(x), limit)
            if common and label in ['soft', 'linkedSoft']:
                take //= 2
            xx.extend(x[:take]); yy.extend([CLASSES.index(label)]*take); meta.extend(mm[:take])
    assert len(xx) == len(yy) == len(meta)
    return np.asarray(xx, np.float32).reshape(-1, 12, 11, 1), np.asarray(yy), meta


def reference_report():
    if not collect():
        return
    p = ROOT/'design/training_submission.json'
    if not p.exists():
        a = batch('train', 'train', array='1-'+str(len(read(ROOT/'design/models.json'))), mem=16, cpus=4, hours=4)
        b = batch('select', 'select', dependency=a, mem=16, cpus=4, hours=3)
        write(p, dict(training=a, selection=b))
        note('All23,100 development regions complete. Four CNNs compare5%/20% starting-frequency ranges and800/2,700 examples/class; final genealogies remain closed.')


def train(i):
    import tensorflow as tf
    from keras.callbacks import EarlyStopping, ModelCheckpoint
    from tensorflow.keras.preprocessing.image import ImageDataGenerator
    tf.config.threading.set_intra_op_parallelism_threads(int(os.environ.get('TF_NUM_INTRAOP_THREADS', '4')))
    tf.config.threading.set_inter_op_parallelism_threads(1)
    tf.keras.utils.set_random_seed(20261030)
    t = read(ROOT/'design/models.json')[i-1]; d = ROOT/'models'/f'model_{i:02d}'; d.mkdir(exist_ok=True)
    if (d/'complete.json').exists():
        return
    start = time.monotonic(); h = cnn(); cfg = read(ROOT/'design/contract.json')
    x, y, _ = library('train', t['band'], t['train_per_class'])
    v, vy, _ = library('early_stop', t['band'])
    expected = np.full(5, t['train_per_class'])
    deferred = ROOT/'design/deferred_reference.json'
    if deferred.exists():
        expected = np.asarray(read(deferred)['expected_train_counts_by_model'][str(i)])
    actual_counts = np.bincount(y, minlength=5)
    assert np.array_equal(actual_counts, expected), (actual_counts.tolist(), expected.tolist())
    a = x.reshape(len(x), -1); median = np.nanmedian(np.where(np.isfinite(a), a, np.nan), axis=0); median[~np.isfinite(median)] = 0
    x = h.impute(x, median)
    prep = dict(mean=float(x.mean()), std=float(x.std()), feature_medians=median.tolist(), class_order=CLASSES, seed=20261030, task=t)
    write(d/'preprocessing.json', prep)
    m = h.model_architecture(); (d/'model.json').write_text(m.to_json())
    val = h.standardize(h.impute(v, median), prep['mean'], prep['std'])
    monitor = cfg.get('early_stopping_monitor', 'val_accuracy')
    history = m.fit(ImageDataGenerator(horizontal_flip=True).flow(h.standardize(x, prep['mean'], prep['std']), tf.keras.utils.to_categorical(y, 5), batch_size=32, seed=20261030),
        validation_data=(val, tf.keras.utils.to_categorical(vy, 5)), epochs=cfg.get('max_epochs', 40), verbose=2,
        callbacks=[EarlyStopping(monitor=monitor, min_delta=.001, patience=5),
                   ModelCheckpoint(str(d/'model.weights.h5'), monitor=monitor, save_best_only=True, save_weights_only=True)])
    write(d/'history.json', {k: list(map(float, v)) for k, v in history.history.items()})
    m.load_weights(d/'model.weights.h5')
    write(d/'early_stop_metrics.json', metrics(vy, m.predict(val, verbose=0)))
    write(d/'complete.json', dict(state='complete', seconds=time.monotonic()-start, task=t, final_read=False,
        train_counts=actual_counts.tolist(), early_stop_counts=np.bincount(vy, minlength=5).tolist(),
        provisional=deferred.exists()))


def load_model(i):
    from keras.models import model_from_json
    d = ROOT/'models'/f'model_{i:02d}' if i else PREV/'models/model_02'
    m = model_from_json((d/'model.json').read_text()); m.load_weights(d/'model.weights.h5')
    return m, read(d/'preprocessing.json')


def predict(model, prep, x):
    h = cnn()
    return model.predict(h.standardize(h.impute(x, np.asarray(prep['feature_medians'])), prep['mean'], prep['std']), verbose=0)


def metrics(y, p):
    from sklearn.metrics import roc_auc_score
    z = cnn().metrics(y, p)
    z['central_vs_neutral_plus_linked_AUC'] = z.pop('sweep_ROC_AUC')
    z['central_vs_neutral_plus_linked_AP'] = z.pop('sweep_average_precision')
    keep = np.isin(y, [0, 1, 2]); score = p[:, 0]+p[:, 2]
    z['selection_vs_neutral_AUC'] = float(roc_auc_score(y[keep] != 1, score[keep]))
    for label, index in [('hard', 0), ('soft', 2)]:
        k = np.isin(y, [1, index])
        z[label+'_vs_neutral_AUC'] = float(roc_auc_score(y[k] == index, score[k]))
    k = np.isin(y, [0, 2])
    z['hard_vs_soft_AUC'] = float(roc_auc_score(y[k] == 0, p[k, 0]/np.maximum(p[k, 0]+p[k, 2], 1e-15)))
    rec = np.array([z['recall'][c] for c in CLASSES]); prec = np.array([z['precision'][c] for c in CLASSES])
    z['macroF1'] = float(np.mean(np.divide(2*rec*prec, rec+prec, out=np.zeros(5), where=rec+prec > 0)))
    return z


def evaluate(role):
    summaries = []; predictions = []
    model_ids = [t['model_id'] for t in read(ROOT/'design/models.json')]
    if read(ROOT/'design/contract.json').get('include_legacy_baseline', True):
        model_ids = [0]+model_ids
    for i in model_ids:
        model, prep = load_model(i)
        for panel in ['05', '20', 'common']:
            x, y, meta = library(role, panel if panel != 'common' else '05', common=panel == 'common')
            p = predict(model, prep, x); mm = metrics(y, p)
            summaries.append(dict(model_id=i, reference='previous_50_50_standing_recurrent' if i == 0 else 'standing_only', panel=panel, metrics=mm))
            if role == 'final_test':
                for row, pr in zip(meta, p):
                    predictions.append(dict(model_id=i, panel=panel, **row, predicted_class=CLASSES[int(pr.argmax())],
                                            **{'prob_'+c: float(pr[j]) for j, c in enumerate(CLASSES)}))
        del model
        from keras import backend as K
        K.clear_session()
    write(ROOT/'results'/(role+'_metrics.json'), summaries)
    table(ROOT/'results'/(role+'_comparison.tsv'), [dict(model_id=z['model_id'], reference=z['reference'], panel=z['panel'],
        accuracy=z['metrics']['accuracy'], balanced_accuracy=z['metrics']['balanced_accuracy'],
        selection_vs_neutral_AUC=z['metrics']['selection_vs_neutral_AUC'], hard_vs_soft_AUC=z['metrics']['hard_vs_soft_AUC'],
        **{c+'_recall': z['metrics']['recall'][c] for c in CLASSES},
        **{c+'_precision': z['metrics']['precision'][c] for c in CLASSES}) for z in summaries])
    if predictions:
        table(ROOT/'results/final_predictions.tsv', predictions)
    return summaries


def select():
    models = read(ROOT/'design/models.json')
    for i in [t['model_id'] for t in models]:
        assert (ROOT/'models'/f'model_{i:02d}'/'complete.json').exists(), f'Training model{i} incomplete'
    if (ROOT/'design/final_submission.json').exists():
        return
    scores = evaluate('model_selection')
    eligible = [z for z in scores if z['model_id'] and z['panel'] == 'common']
    best = max(eligible, key=lambda z: (z['metrics']['balanced_accuracy'], z['metrics']['macroF1']))
    write(ROOT/'results/frozen_selection.json', dict(winner=best['model_id'], common_metrics=best['metrics'],
        rule=read(ROOT/'design/contract.json')['selection_rule'], final_genealogies_not_yet_generated=True,
        primary05_models=[t['model_id'] for t in models if t['band']=='05'],
        sensitivity20_models=[t['model_id'] for t in models if t['band']=='20'], final_cannot_change_winner=True))
    tasks = read(ROOT/'design/final_tasks.json')
    a = batch('final_reference', 'simulate_final', array=f'1-{len(tasks)}')
    b = batch('final_report', 'final_report', dependency=a, mem=16, cpus=4, hours=3)
    write(ROOT/'design/final_submission.json', dict(reference=a, report=b, final_regions=3500, winner=best['model_id']))
    baseline_note = ' and the previous classifier' if read(ROOT/'design/contract.json').get('include_legacy_baseline', True) else ''
    note(f'{len(models)} classifiers trained and compared on the same independent panel; model{best["model_id"]} frozen. Generating3,500 fresh final histories; final reports include every model{baseline_note}.')


def final_report():
    if not collect(True):
        return
    summaries = evaluate('final_test')
    choice = read(ROOT/'results/frozen_selection.json')
    best = next(z for z in summaries if z['model_id'] == choice['winner'] and z['panel'] == 'common')
    write(ROOT/'results/completion.json', dict(state='complete', independent_regions=26600, frozen_winner=choice['winner'],
        final_metrics=best['metrics'], final_used_to_change_parameters=False, empirical_labels_replaced=False))
    m = best['metrics']
    note(f'Completed26,600 independent regions and all4CNNs. Frozen winner model{choice["winner"]}: common final5class accuracy{m["accuracy"]:.1%}; selection-versus-neutral AUC{m["selection_vs_neutral_AUC"]:.4f}; soft recall{m["recall"]["soft"]:.1%}. All model/panel results retained; empirical labels unchanged.')


def note(status):
    marker = '<!-- DIPLOSHIC_STANDING_REFERENCE_20261030 -->'
    end = '<!-- /DIPLOSHIC_STANDING_REFERENCE_20261030 -->'
    text = f'''### Standing-only diPloSHIC comparison,30October2026

Status: {status}

Follow the[Aedes empirical study](https://doi.org/10.1093/molbev/msag068)and[author commands](https://github.com/SchriderLab/Detecting_Selection_Aedes_Aegypti_2026):soft references use a previously neutral standing variant, not the prior custom50:50standing/recurrent mixture. Compare f0 uniform near0..0.05 with the[original diPloSHIC](https://pmc.ncbi.nlm.nih.gov/articles/PMC5982824/)range near0..0.20. Numerical lower bound1e-8 avoids literal0; f0 is frequency at selection onset, not mutation age or presence before a clade split. Keep hard,neutral,linkedHard,soft,linkedSoft as five separate classes.

Scope is northern derived only, with the previously accepted winner's moments history fixed:present diploidNe68,664.9247, root141,754.6255, change29,872.2185generations ago. Mutation rate1.5e-8, generation1year, meanr5.65e-9,natural-logSD1.25,log-uniforms1e-4..0.1,fixation age uniform0..47.5974generations,28diploid samples,550kb region/central50kb target remain fixed. Selected sites are uniform within the target subwindow; linked sweeps are in the other10subwindows. These Mimulus settings differ from the mosquito paper's demographic,selection and physical-scale choices; this is an adaptation, not an exact replication. Explicit locality migration is not simulated at selected loci; the existing structured-neutral stress check is separate.

Generate23,100development and3,500final independent histories(total26,600). Shared neutral/hard/linkedHard controls are counted once. Paired nuisance quantiles compare starting-frequency ranges, with distinct genealogy seeds. Compare800and2,700training examples/class using nested subsets of the same training reference:four CNNs, original architecture and early stopping. Each has300early-stopping examples/class and a separate300/class model-selection panel; final panels have500/class. The common panel has equal classes, with soft/linkedSoft split equally across the two f0 ranges; physical mask partitions remain disjoint across roles. Previously extracted masks are reused, but all simulated genealogies are fresh. Select on common development balanced accuracy/macroF1 and freeze before generating final genealogies. Also evaluate the frozen old mixed-mechanism classifier on the same new panels. Technical failures automatically retry identical draws with more memory/time, never a success-only subset. Partitions day,ycga; no Scavenge or artificial concurrency cap.

Report every class recall,precision,confusion matrix; binary selection AUC uses P(hard)+P(soft),true hard/soft versus true neutral only,excluding linked classes. Also report hard/neutral,soft/neutral and hard/soft AUC. Equal-class test precision is not empirical predictive value. Higher performance under one frequency prior does not establish that prior as biological truth. Existing empirical classifications are preserved.

If soft distinction remains poor: (1) inspect hard/soft confusion by f0,s,r and fixation age on fresh tests; (2) audit realized selected-background diversity, because standing origin does not guarantee a soft haplotypic outcome; (3) compare finer spatial summaries, e.g.central5/10/25kb versus50kb, with identical physical regions and compatible empirical features; (4) test haplotype-based summaries if reliable phasing is available; (5) examine a biologically justified selection-strength prior and recombination/observation adequacy, without removing difficult parameter draws to manufacture accuracy. The800vs2,700comparison already tests training coverage. Prefer a published implementation for each substantive follow-up and use another independent final test after further tuning. Recurrent mutation can remain a separately labeled robustness test rather than forcing it into the primary soft class. These are follow-up plans, not already completed tests.

Root:`selection_scans/diploshic_standing_reference_20261030/`; frozen design/commands/software hashes in`design/`; all class errors and AUC in`results/`. Automated Slurm continuations handle references, training, model selection and final evaluation without waiting for another user prompt. Initial timing estimate2–4hours plus queue/slow technical retries; previous15,000region round took about96minutes including retries.
'''
    (ROOT/'README.md').write_text(text+'\n')
    for name in ['09_hard_soft_sweep_test.md', '20_current_chapter_results_summary.md', '21_progress_report_analysis_inventory.md']:
        p = BASE/name; s = p.read_text()
        if marker in s:
            a = s.index(marker); b = s.index(end, a)+len(end); s = s[:a]+s[b:]
        p.write_text(s.rstrip()+'\n\n'+marker+'\n'+text+'\n'+end+'\n')


if __name__ == '__main__':
    fn = globals()[sys.argv[1]]
    fn(int(sys.argv[2])) if len(sys.argv) > 2 else fn()
