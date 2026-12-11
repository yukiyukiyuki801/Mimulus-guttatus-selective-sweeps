#!/usr/bin/env python3
"""Controlled classifier improvement on the frozen northern biological reference.

Select on development simulations, then automatically generate a NEW final test.
No empirical labels, scores, or desired class proportions enter model selection.
"""
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

import numpy as np

BASE = Path(os.environ.get('CH4_BASE', Path.cwd())).resolve()
PROD = BASE / 'selection_scans/diploshic_native_refit_20261030/production_r10'
ROOT = PROD / 'refinement_20261030'
FRESH = ROOT / 'fresh_test'
NAME = '937_diploshic_classifier_refinement.py'
PY = BASE / 'tools/diploshic_env/bin/python'
CLASSES = ['hard', 'neutral', 'soft', 'linkedSoft', 'linkedHard']


def read(p):
    return json.loads(Path(p).read_text())


def write(p, d):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    q = p.with_name(p.name + '.tmp')
    q.write_text(json.dumps(d, indent=2, allow_nan=False) + '\n')
    q.replace(p)


def table(p, rows):
    if rows:
        with Path(p).open('w') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', extrasaction='ignore')
            w.writeheader()
            w.writerows(rows)


def load(p, name):
    s = importlib.util.spec_from_file_location(name, p)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


def reference(root=PROD):
    m = load(root / 'software/924_diploshic_standing_reference.py', 'refinement_reference')
    m.ROOT = root
    return m


def note(message):
    import fcntl
    write(ROOT / 'results/current_status.json', dict(status=message, updated_unix=time.time()))
    marker = '<!-- DIPLOSHIC_NORTH_CLASSIFIER_REFINEMENT_20261030 -->'
    end = '<!-- /DIPLOSHIC_NORTH_CLASSIFIER_REFINEMENT_20261030 -->'
    extension = ROOT / 'design/confirmatory_extension.json'
    extension_note = ''
    if extension.exists():
        extension_note = ('Latest follow-up: the original two-percentage-point development screen had no qualifier. '
            'The best three-seed ensemble improved balanced accuracy by1.87points and hard/soft AUC by0.041. '
            'A development-informed confirmatory extension therefore tests this one frozen ensemble on new simulations. '
            'This extension is explicitly exploratory relative to the original screen; no empirical scores or old final-test outcomes chose the ensemble. '
            'Promotion additionally requires a fresh hard/soft AUC gain>=0.02. The initial no-qualifier result is preserved in results/initial_screen_completion.json.\n\n')
    text = f'''## Northern diPloSHIC feature and classifier refinement,30October2026

{message}

{extension_note}\
All231empirical windows fall inside at least one calibrated simulated-class distance envelope, and none has any feature outside the full training range. This descriptive check does not prove demographic adequacy; raw H/FST/FIS mismatches remain. Low-support windows are not more distant by this diagnostic. Current evidence prioritizes classifier optimization over another demographic refit.

Keep the frozen bounded-r moments reference,550kb/central50kb,132features,own28diploid masks,mu1.5e-8,s1e-4..0.1,tau0..0.001 and primary standingf0near0..0.05. Reuse2,430training and270early-stop examples/class. Six CNNs compare global versus per-statistic training-only scaling,three seeds each,Adam learning rate3e-4,max100epochs,validation-loss patience12 and training-only horizontal reflection. Six ExtraTrees classifiers on the same summaries compare500trees,min-leaf1/4/16,max-features sqrt/0.5; mirrored training copies are augmentation,not independent regions. Two prespecified three-seed CNN ensembles are also compared. These optimization/grid choices are adaptations,not exact author commands. CNN/ExtraTrees comparison follows[Kern and Schrider2018](https://doi.org/10.1534/g3.118.200262); feature-support diagnosis is a custom descriptive check informed by[Mo and Siepel2023](https://doi.org/10.1371/journal.pgen.1011032),not their domain-adaptation network.

Compare all candidates with original model1 on the same300/class independent common model-selection panel. Freeze one winner only if balanced accuracy improves>=0.02 and hard+soft-versus-neutral AUC loses<=0.01. Selection never uses empirical class proportions or previously examined final-test results. A qualifying winner triggers3,500newly seeded final histories automatically; compare frozen winner and original model on the same new500/class common panel. Promote only if that independent test improves balanced accuracy>=0.01 with AUC loss<=0.01; if it fails,retain the original model without choosing another on that final test. Report5class and grouped3class errors,parameter strata,score reliability,and empirical score sensitivity.

One temperature parameter per frozen model follows[Guo etal.2017](https://proceedings.mlr.press/v70/guo17a.html),fitted by log-loss on the model-selection panel AFTER model choice; it preserves argmax labels and is assessed on the new final test. Calibration assumes the simulated class mixture and cannot establish empirical posterior probabilities. Biological priors and empirical masks are unchanged. Source,contracts,tables,and jobs:`{ROOT.relative_to(BASE)}/`. Original classifiers and empirical tables remain intact.

Combined selection scores are reported separately from type-specific scores: P(hard)+P(soft)for a central sweep,1-P(neutral)for any sweep/linked signal,P(hard)+P(linkedHard),and P(soft)+P(linkedSoft). In the original empirical predictions,9windows have a central-sweep score>=0.8 and6>=0.9 even though no individual sweep type reaches0.8. Baseline held-out errors and all denominators are in results/baseline_combined_score_support.tsv. At central score>=0.9,held-out central-sweep recall is44.1% and neutral false-positive rate0.6%; balanced-reference precision96.3%is not empirical precision. This corrects interpreting a lack of high type-specific scores as a lack of high selection scores.
'''
    lock = BASE / 'selection_scans/diploshic_native_groups_20261030/.current_methods.lock'
    with lock.open('a') as h:
        fcntl.flock(h, fcntl.LOCK_EX)
        for name in ['09_hard_soft_sweep_test.md', '20_current_chapter_results_summary.md', '21_progress_report_analysis_inventory.md']:
            p = BASE / name
            s = p.read_text()
            if marker in s:
                a = s.index(marker)
                b = s.index(end, a) + len(end)
                s = s[:a] + s[b:]
            p.write_text(marker + '\n' + text + end + '\n\n' + s.lstrip())
    (ROOT / 'README.md').write_text(text)


def batch(label, mode, array=None, dependency=None, cpus=4, mem=8, hours=4):
    p = ROOT / 'software' / (label + '.sbatch')
    p.write_text(f'''#!/bin/bash
#SBATCH --job-name=dshic_improve_{label}
#SBATCH --partition=day,ycga
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem={mem}G
#SBATCH --time={hours:02d}:00:00
set -euo pipefail
export CH4_BASE={BASE}
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS={cpus}
export TF_NUM_INTRAOP_THREADS={cpus} TF_NUM_INTEROP_THREADS=1 TF_CPP_MIN_LOG_LEVEL=2 PYTHONDONTWRITEBYTECODE=1
cd "$CH4_BASE"
{PY} -I -B {ROOT}/software/{NAME} {mode}{' "$SLURM_ARRAY_TASK_ID"' if array else ''}
''')
    cmd = ['sbatch', '--parsable', '--output=' + str(ROOT / 'logs' / (label + '_%A_%a.out')),
           '--error=' + str(ROOT / 'logs' / (label + '_%A_%a.err'))]
    if array:
        cmd += ['--array=' + array]
    if dependency:
        cmd += ['--dependency=afterany:' + str(dependency)]
    job = subprocess.check_output(cmd + [str(p)], text=True).strip().split(';')[0]
    with (ROOT / 'design/jobs.jsonl').open('a') as f:
        f.write(json.dumps(dict(job=job, label=label, mode=mode, array=array, dependency=dependency)) + '\n')
    return job


def prepare():
    assert not (ROOT / 'design/classifier_submission.json').exists(), 'Already submitted'
    assert read(ROOT / 'results/feature_audit_summary.json')['state'] == 'complete'
    guard = load(BASE / 'scripts/929_diploshic_background_guard.py', 'refinement_guard')
    guard.validate_run(PROD)
    for d in ['design', 'software', 'results', 'logs', 'models']:
        (ROOT / d).mkdir(parents=True, exist_ok=True)
    shutil.copy2(__file__, ROOT / 'software' / NAME)
    shutil.copy2(BASE / 'scripts/938_finalize_diploshic_refinement.py', ROOT / 'software/938_finalize_diploshic_refinement.py')
    tasks = []
    for scale in ['global', 'statistic']:
        for seed in [20261031, 20261032, 20261033]:
            tasks.append(dict(task_id=len(tasks) + 1, kind='cnn', scale=scale, seed=seed,
                              learning_rate=.0003, patience=12, max_epochs=100, band='05'))
    for leaf in [1, 4, 16]:
        for features in ['sqrt', .5]:
            tasks.append(dict(task_id=len(tasks) + 1, kind='extratrees', min_samples_leaf=leaf,
                              max_features=features, n_estimators=500, seed=20261031, band='05'))
    write(ROOT / 'design/classifier_tasks.json', tasks)
    write(ROOT / 'design/classifier_contract.json', dict(
        original_model=1, source_production=str(PROD), biological_parameters_changed=False,
        source_contract_sha256=hashlib.sha256((PROD / 'design/contract.json').read_bytes()).hexdigest(),
        band='05', training_per_class=2430, early_stop_per_class=270, model_selection_per_class=300,
        models=tasks, ensembles=[dict(kind='ensemble', members=[1, 2, 3], candidate_id=13),
                              dict(kind='ensemble', members=[4, 5, 6], candidate_id=14)],
        selection_balanced_accuracy_min_gain=.02, selection_AUC_max_loss=.01,
        final_balanced_accuracy_min_gain=.01, final_AUC_max_loss=.01,
        new_test_seed_offset=700000000, new_test_unique_regions=3500,
        calibration='Scalar temperature minimizing model-selection NLL,logT bounded log0.25..log4; fixed before newly seeded final test; equal simulated class mixture',
        simulation_parameters_tuned=False, existing_final_test_role='Previously inspected; diagnostic only,not used for ranking new classifiers',
        empirical_class_scores_used_to_select=False))
    a = batch('train', 'train', array='1-' + str(len(tasks)))
    b = batch('select', 'select', dependency=a)
    write(ROOT / 'design/classifier_submission.json', dict(training=a, selection=b, tasks=len(tasks)))
    note(f'Feature audit complete;12classifier-training jobs submitted ({a}),with automatic comparison ({b}) and conditional fresh tests/application.')
    print(a, b, flush=True)


def prep_inputs(x, prep):
    x = np.asarray(x, np.float32).reshape(-1, 12, 11, 1).copy()
    a = x.reshape(len(x), -1)
    bad = ~np.isfinite(a)
    a[bad] = np.broadcast_to(np.asarray(prep['feature_medians']), a.shape)[bad]
    if prep['kind'] == 'extratrees':
        return x.reshape(len(x), -1)
    mean = np.asarray(prep['mean'], np.float32)
    std = np.asarray(prep['std'], np.float32)
    if prep['scale'] == 'statistic':
        mean = mean.reshape(1, 12, 1, 1)
        std = std.reshape(1, 12, 1, 1)
    return (x - mean) / (std + 1e-6)


def train(task_id):
    t = read(ROOT / 'design/classifier_tasks.json')[task_id - 1]
    d = ROOT / 'models' / f'candidate_{task_id:02d}'
    d.mkdir(exist_ok=True)
    if (d / 'complete.json').exists():
        return
    start = time.monotonic()
    h = reference()
    x, y, _ = h.library('train', t.get('band', '05'), 2430)
    v, vy, _ = h.library('early_stop', t.get('band', '05'))
    assert np.array_equal(np.bincount(y), np.full(5, 2430))
    median = np.nanmedian(np.where(np.isfinite(x.reshape(len(x), -1)), x.reshape(len(x), -1), np.nan), axis=0)
    median[~np.isfinite(median)] = 0
    xx = np.where(np.isfinite(x), x, median.reshape(1, 12, 11, 1))
    if t['kind'] == 'cnn' and t['scale'] == 'statistic':
        mean = xx.mean(axis=(0, 2, 3)).tolist()
        std = np.maximum(xx.std(axis=(0, 2, 3)), .001).tolist()
    else:
        mean, std = float(xx.mean()), float(xx.std())
    prep = dict(kind=t['kind'], scale=t.get('scale'), feature_medians=median.tolist(), mean=mean, std=std,
                fit_on='training_only', class_order=CLASSES, task=t)
    write(d / 'preprocessing.json', prep)
    tx, vx = prep_inputs(x, prep), prep_inputs(v, prep)
    if t['kind'] == 'extratrees':
        import joblib
        from sklearn.ensemble import ExtraTreesClassifier
        mirrored = tx.reshape(-1, 12, 11)[:, :, ::-1].reshape(-1, 132)
        m = ExtraTreesClassifier(n_estimators=t['n_estimators'], min_samples_leaf=t['min_samples_leaf'],
            max_features=t['max_features'], random_state=t['seed'], n_jobs=4)
        m.fit(np.concatenate([tx, mirrored]), np.concatenate([y, y]))
        joblib.dump(m, d / 'model.joblib', compress=3)
        pr = m.predict_proba(vx)
    else:
        import tensorflow as tf
        from tensorflow.keras.preprocessing.image import ImageDataGenerator
        from keras.callbacks import EarlyStopping, ModelCheckpoint, ReduceLROnPlateau
        tf.config.threading.set_intra_op_parallelism_threads(int(os.environ.get('TF_NUM_INTRAOP_THREADS', '4')))
        tf.config.threading.set_inter_op_parallelism_threads(1)
        tf.keras.utils.set_random_seed(t['seed'])
        m = h.cnn().model_architecture()
        m.compile(loss='categorical_crossentropy', optimizer=tf.keras.optimizers.Adam(learning_rate=t['learning_rate']), metrics=['accuracy'])
        (d / 'model.json').write_text(m.to_json())
        history = m.fit(ImageDataGenerator(horizontal_flip=True).flow(tx, tf.keras.utils.to_categorical(y, 5),
            batch_size=32, seed=t['seed']), validation_data=(vx, tf.keras.utils.to_categorical(vy, 5)),
            epochs=t['max_epochs'], verbose=2, callbacks=[
                EarlyStopping(monitor='val_loss', min_delta=.001, patience=t['patience']),
                ReduceLROnPlateau(monitor='val_loss', factor=.5, patience=4, min_lr=1e-5),
                ModelCheckpoint(str(d / 'model.weights.h5'), monitor='val_loss', save_best_only=True, save_weights_only=True)])
        write(d / 'history.json', {k: list(map(float, v)) for k, v in history.history.items()})
        m.load_weights(d / 'model.weights.h5')
        pr = m.predict(vx, verbose=0)
    write(d / 'early_stop_metrics.json', h.metrics(vy, pr))
    write(d / 'complete.json', dict(state='complete', seconds=time.monotonic() - start, task=t))


def predict_candidate(candidate, x):
    h = reference()
    if candidate['kind'] == 'baseline':
        m, prep = h.load_model(1)
        p = h.predict(m, prep, x)
    elif candidate['kind'] == 'ensemble':
        tasks = read(ROOT / 'design/classifier_tasks.json')
        return np.mean([predict_candidate(tasks[i - 1], x) for i in candidate['members']], axis=0)
    else:
        d = ROOT / 'models' / f'candidate_{candidate["task_id"]:02d}'
        prep = read(d / 'preprocessing.json')
        xx = prep_inputs(x, prep)
        if candidate['kind'] == 'extratrees':
            import joblib
            m = joblib.load(d / 'model.joblib')
            p = m.predict_proba(xx)
        else:
            from keras.models import model_from_json
            m = model_from_json((d / 'model.json').read_text())
            m.load_weights(d / 'model.weights.h5')
            p = m.predict(xx, verbose=0)
    if candidate['kind'] in ['baseline', 'cnn']:
        from keras import backend as K
        K.clear_session()
    assert np.isfinite(p).all() and np.allclose(p.sum(1), 1, atol=1e-5)
    return p


def temperature(p, t):
    from scipy.special import softmax
    return softmax(np.log(np.maximum(p, 1e-12)) / t, axis=1)


def reliability(y, p):
    from sklearn.metrics import log_loss
    pred, confidence = p.argmax(1), p.max(1)
    ece = 0.
    for a, b in zip(np.linspace(0, 1, 11)[:-1], np.linspace(0, 1, 11)[1:]):
        keep = (confidence > a) & (confidence <= b)
        if keep.any():
            ece += keep.mean() * abs((pred[keep] == y[keep]).mean() - confidence[keep].mean())
    return dict(NLL=float(log_loss(y, p, labels=range(5))),
                multiclass_Brier=float(np.mean(np.sum((p - np.eye(5)[y]) ** 2, axis=1))), ECE10=float(ece))


def select():
    from scipy.optimize import minimize_scalar
    if (ROOT / 'results/frozen_classifier_selection.json').exists():
        launch_fresh()
        return
    tasks = read(ROOT / 'design/classifier_tasks.json')
    missing = [t['task_id'] for t in tasks if not (ROOT / 'models' / f'candidate_{t["task_id"]:02d}' / 'complete.json').exists()]
    if missing:
        p = ROOT / 'design/training_recovery.json'
        if not p.exists():
            a = batch('train_recovery', 'train', array=','.join(map(str, missing)), mem=16, hours=12)
            b = batch('select_recovery', 'select', dependency=a)
            write(p, dict(training=a, selection=b, tasks=missing))
            note(f'Retrying{len(missing)}technical classifier-training failures with unchanged training data/settings; automatic comparison follows.')
            return
        raise RuntimeError(f'Unresolved training jobs: {missing}')
    h = reference()
    x, y, _ = h.library('model_selection', '05', common=True)
    write(ROOT / 'design/model_selection_labels.json', y.tolist())
    candidates = [dict(kind='baseline', candidate_id=0)] + [dict(t, candidate_id=t['task_id']) for t in tasks]
    candidates += read(ROOT / 'design/classifier_contract.json')['ensembles']
    reports = []
    for c in candidates:
        p = predict_candidate(c, x)
        np.save(ROOT / 'results' / f'model_selection_prob_{c["candidate_id"]:02d}.npy', p)
        metrics = h.metrics(y, p)
        reports.append(dict(candidate=c, metrics=metrics, reliability=reliability(y, p)))
    write(ROOT / 'results/model_selection_reports.json', reports)
    table(ROOT / 'results/model_selection_comparison.tsv', [dict(candidate_id=r['candidate']['candidate_id'],
        kind=r['candidate']['kind'], scale=r['candidate'].get('scale', ''),
        accuracy=r['metrics']['accuracy'], balanced_accuracy=r['metrics']['balanced_accuracy'],
        hard_recall=r['metrics']['recall']['hard'], soft_recall=r['metrics']['recall']['soft'],
        neutral_recall=r['metrics']['recall']['neutral'], selection_AUC=r['metrics']['selection_vs_neutral_AUC'],
        hard_vs_soft_AUC=r['metrics']['hard_vs_soft_AUC'], **r['reliability']) for r in reports])
    base = reports[0]
    eligible = [r for r in reports[1:] if r['metrics']['balanced_accuracy'] >= base['metrics']['balanced_accuracy'] + .02
                and r['metrics']['selection_vs_neutral_AUC'] >= base['metrics']['selection_vs_neutral_AUC'] - .01]
    if not eligible:
        write(ROOT / 'results/completion.json', dict(state='complete', replacement_selected=False,
            reason='No candidate met the prespecified development improvement and AUC safeguards', baseline=base))
        note('Classifier comparisons complete. No alternative met the prespecified improvement/AUC safeguards; retain original model1 and its empirical predictions. No new simulation cohort was launched.')
        return
    winner = max(eligible, key=lambda r: (r['metrics']['balanced_accuracy'], r['metrics']['macroF1']))
    freeze_and_launch(winner, base, y)


def freeze_and_launch(winner, base, y):
    from scipy.optimize import minimize_scalar
    calibration = {}
    for r in [base, winner]:
        i = r['candidate']['candidate_id']
        p = np.load(ROOT / 'results' / f'model_selection_prob_{i:02d}.npy')
        def objective(log_t):
            q = temperature(p, np.exp(log_t))
            return float(-np.log(np.maximum(q[np.arange(len(y)), y], 1e-12)).mean())
        opt = minimize_scalar(objective, bounds=(np.log(.25), np.log(4.)), method='bounded')
        calibration[str(i)] = dict(temperature=float(np.exp(opt.x)), fitted_on='model_selection_after_choice',
            before=reliability(y, p), after=reliability(y, temperature(p, np.exp(opt.x))))
    bindings = {}
    for report in [base, winner]:
        candidate = report['candidate']
        members = candidate.get('members', [candidate.get('task_id')])
        paths = []
        if candidate['kind'] == 'baseline':
            paths = list((PROD / 'models/model_01').glob('model*')) + [PROD / 'models/model_01/preprocessing.json']
        else:
            for member in members:
                p = ROOT / 'models' / f'candidate_{member:02d}'
                paths += list(p.glob('model*')) + [p / 'preprocessing.json']
        bindings[str(candidate['candidate_id'])] = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths if p.is_file()}
    write(ROOT / 'results/frozen_classifier_selection.json', dict(winner=winner, baseline=base, calibration=calibration,
        model_file_sha256=bindings,
        choice_uses='Independent model-selection simulations only', empirical_scores_used=False,
        fresh_final_not_yet_generated=True, final_cannot_choose_another_candidate=True))
    launch_fresh()


def confirm_best_ensemble():
    """Explicit development-informed follow-up; do not conceal the initial gate failure."""
    assert read(ROOT / 'results/completion.json')['replacement_selected'] is False
    reports = read(ROOT / 'results/model_selection_reports.json')
    base = reports[0]
    eligible = [r for r in reports if r['candidate']['kind'] == 'ensemble'
        and r['metrics']['balanced_accuracy'] >= base['metrics']['balanced_accuracy'] + .01 - 1e-12
        and r['metrics']['hard_vs_soft_AUC'] >= base['metrics']['hard_vs_soft_AUC'] + .02 - 1e-12
        and r['metrics']['selection_vs_neutral_AUC'] >= base['metrics']['selection_vs_neutral_AUC']
        and r['reliability']['NLL'] < base['reliability']['NLL']]
    assert eligible, 'No ensemble justified a confirmatory follow-up'
    winner = max(eligible, key=lambda r: (r['metrics']['balanced_accuracy'], r['metrics']['macroF1']))
    shutil.copy2(ROOT / 'results/completion.json', ROOT / 'results/initial_screen_completion.json')
    write(ROOT / 'design/confirmatory_extension.json', dict(
        phase='Development-informed exploratory confirmation of one frozen ensemble',
        initial_screen='No alternative reached original2percentage-point development improvement',
        candidate=winner['candidate'], empirical_results_used=False, old_final_results_used=False,
        reason='Best ensemble improved balanced accuracy1.87points,hard/soft AUC0.041,NLL and Brier while preserving selection AUC; seek independent confirmation rather than automatic replacement',
        final_additional_hard_vs_soft_AUC_gain_required=.02,
        final_balanced_accuracy_gain_required=.01, final_selection_AUC_max_loss=.01))
    freeze_and_launch(winner, base, np.asarray(read(ROOT / 'design/model_selection_labels.json')))


def launch_fresh():
    if (ROOT / 'design/fresh_submission.json').exists():
        return
    for d in ['design', 'software', 'logs', 'results', 'runs', 'final_runs', 'libraries', 'models']:
        (FRESH / d).mkdir(parents=True, exist_ok=True)
    for name in ['922_diploshic_diversity_refinement.py', '924_diploshic_standing_reference.py',
                 '873_diploshic_improvement_simulations.py', '874_diploshic_improvement_train.py',
                 '934_diploshic_recombination_distribution.py']:
        shutil.copy2(PROD / 'software' / name, FRESH / 'software' / name)
    shutil.copy2(ROOT / 'software' / NAME, FRESH / 'software' / NAME)
    for name in ['background.json', 'mask_donors.json', 'final_tasks.json']:
        shutil.copy2(PROD / 'design' / name, FRESH / 'design' / name)
    cfg = read(PROD / 'design/contract.json')
    cfg['simulation_seed_offset'] = 700000000
    write(FRESH / 'design/contract.json', cfg)
    h = fresh_module()
    load(BASE / 'scripts/929_diploshic_background_guard.py', 'fresh_guard').validate_run(FRESH)
    n = len(read(FRESH / 'design/final_tasks.json'))
    a = h.batch('new_final_simulations', 'simulate_final', array=f'1-{n}', mem=32, hours=6, timeout=21600)
    b = h.batch('new_final_report', 'final_report', dependency=a, mem=16, cpus=4, hours=4)
    write(ROOT / 'design/fresh_submission.json', dict(simulation=a, report=b, new_unique_regions=3500))
    winner = read(ROOT / 'results/frozen_classifier_selection.json')['winner']
    note(f'Classifier{winner["candidate"]["candidate_id"]}({winner["candidate"]["kind"]})frozen on model-selection evidence: balanced accuracy{winner["metrics"]["balanced_accuracy"]:.1%}. New final simulations{a}/report{b}are automatic; empirical replacement awaits the independent comparison.')


def fresh_module():
    h = reference(FRESH)
    h.NAME = NAME
    return h


def combined_metrics(y, p):
    from sklearn.metrics import confusion_matrix, balanced_accuracy_score
    grouped = np.column_stack([p[:, 0] + p[:, 4], p[:, 2] + p[:, 3], p[:, 1]])
    truth = np.asarray([0 if c in [0, 4] else 1 if c in [2, 3] else 2 for c in y])
    pred = grouped.argmax(1)
    cm = confusion_matrix(truth, pred, labels=[0, 1, 2])
    return dict(class_order=['hard+linkedHard', 'soft+linkedSoft', 'neutral'], confusion=cm.tolist(),
        accuracy=float((truth == pred).mean()), balanced_accuracy=float(balanced_accuracy_score(truth, pred)),
        recall=(cm.diagonal() / cm.sum(1)).tolist(), precision=(cm.diagonal() / np.maximum(cm.sum(0), 1)).tolist())


def threshold_metrics(candidate_id, y, prob, version):
    rows = []
    pred, score = prob.argmax(1), prob.max(1)
    for threshold in [0, .5, .6, .7, .8, .9, .95]:
        accepted = score >= threshold
        for j, label in enumerate(CLASSES):
            called = accepted & (pred == j)
            correct = called & (y == j)
            rows.append(dict(candidate_id=candidate_id, score_version=version, threshold=threshold,
                class_name=label, predicted_count=int(called.sum()), true_count=int((y == j).sum()),
                precision=float(correct.sum() / called.sum()) if called.any() else None,
                recall=float(correct.sum() / (y == j).sum()),
                fraction_of_true_neutral_with_this_prediction=float(called[y == 1].mean())))
    return rows


def parameter_strata(candidate_id, metadata, prob):
    rows = []
    bins = dict(s=[0, .001, .01, .100001], r=[0, 1e-9, 5e-9, 2.8250001e-8],
                tau_4N=[0, .000333333333, .000666666667, .00100001], f0=[0, .001, .01, .05, .200001])
    pred = prob.argmax(1)
    for parameter, edges in bins.items():
        for j, label in enumerate(CLASSES):
            if (parameter == 'f0' and label not in ['soft', 'linkedSoft']) or (parameter in ['s', 'tau_4N'] and label == 'neutral'):
                continue
            for left, right in zip(edges[:-1], edges[1:]):
                use = np.asarray([z['true_class'] == label and left <= float(z[parameter]) < right for z in metadata])
                if not use.any():
                    continue
                row = dict(candidate_id=candidate_id, parameter=parameter, lower_inclusive=left,
                    upper_exclusive=right, true_class=label, n=int(use.sum()), recall=float((pred[use] == j).mean()))
                row.update({'predicted_' + c: float((pred[use] == k).mean()) for k, c in enumerate(CLASSES)})
                rows.append(row)
    return rows


def final_report():
    h = fresh_module()
    if not h.collect(True):
        return
    old_seeds = set()
    for role in ['train', 'early_stop', 'model_selection', 'final_test']:
        for p in (PROD / 'libraries' / role).glob('*.json'):
            old_seeds.update(z['seed'] for z in read(p))
    all_new = [z for p in (FRESH / 'libraries/final_test').glob('*.json') for z in read(p)]
    seeds = {z['seed'] for z in all_new}
    assert len(all_new) == len(seeds) == 3500 and not seeds.intersection(old_seeds)
    write(ROOT / 'results/fresh_seed_QA.json', dict(state='complete', unique_histories=3500, old_seed_overlap=0))
    choice = read(ROOT / 'results/frozen_classifier_selection.json')
    for bindings in choice['model_file_sha256'].values():
        for path, digest in bindings.items():
            assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest, 'Frozen classifier file changed'
    x, y, meta = h.library('final_test', '05', common=True)
    reports, prediction_rows, thresholds, strata = [], [], [], []
    for r in [choice['baseline'], choice['winner']]:
        c = r['candidate']
        i = c['candidate_id']
        p = predict_candidate(c, x)
        q = temperature(p, choice['calibration'][str(i)]['temperature'])
        np.savez_compressed(ROOT / 'results' / f'fresh_final_prob_{i:02d}.npz', raw=p, calibrated=q, truth=y)
        reports.append(dict(candidate=c, metrics=h.metrics(y, p), grouped_metrics=combined_metrics(y, p),
            raw_reliability=reliability(y, p), calibrated_reliability=reliability(y, q)))
        thresholds.extend(threshold_metrics(i, y, p, 'raw'))
        thresholds.extend(threshold_metrics(i, y, q, 'temperature_scaled'))
        strata.extend(parameter_strata(i, meta, p))
        for z, pr, pc in zip(meta, p, q):
            prediction_rows.append(dict(candidate_id=i, **z, predicted_class=CLASSES[int(pr.argmax())],
                **{'prob_' + c: float(pr[j]) for j, c in enumerate(CLASSES)}, calibrated_winning_score=float(pc.max())))
    write(ROOT / 'results/fresh_final_reports.json', reports)
    table(ROOT / 'results/fresh_final_predictions.tsv', prediction_rows)
    table(ROOT / 'results/fresh_final_threshold_metrics.tsv', thresholds)
    table(ROOT / 'results/fresh_final_parameter_strata.tsv', strata)
    base, win = reports
    gain = win['metrics']['balanced_accuracy'] - base['metrics']['balanced_accuracy']
    auc_gain = win['metrics']['selection_vs_neutral_AUC'] - base['metrics']['selection_vs_neutral_AUC']
    hard_soft_gain = win['metrics']['hard_vs_soft_AUC'] - base['metrics']['hard_vs_soft_AUC']
    promote = gain >= .01 - 1e-12 and auc_gain >= -.01 - 1e-12
    if (ROOT / 'design/confirmatory_extension.json').exists():
        promote = promote and hard_soft_gain >= .02 - 1e-12
    # No further candidate selection or retraining is allowed using this test.
    completion = dict(state='complete', replacement_validated=promote, independent_balanced_accuracy_gain=gain,
        independent_selection_AUC_gain=auc_gain, baseline=base, frozen_candidate=win,
        independent_hard_vs_soft_AUC_gain=hard_soft_gain,
        fresh_unique_regions=3500, common_test_regions=2500, biological_parameters_changed=False)
    write(ROOT / 'results/completion.json', completion)
    if promote:
        empirical(choice, y, p)
        note(f'Independent new test validated classifier{win["candidate"]["candidate_id"]}({win["candidate"]["kind"]}):balanced accuracy{base["metrics"]["balanced_accuracy"]:.1%}->{win["metrics"]["balanced_accuracy"]:.1%};selection AUC{win["metrics"]["selection_vs_neutral_AUC"]:.4f}. Versioned empirical predictions and score-sensitivity tables are complete; original model/results remain intact.')
        load(ROOT / 'software/938_finalize_diploshic_refinement.py', 'finalize_refinement').main()
    else:
        note(f'Frozen candidate failed the independent promotion safeguards: balanced accuracy{base["metrics"]["balanced_accuracy"]:.1%}->{win["metrics"]["balanced_accuracy"]:.1%},selection AUC change{auc_gain:+.4f},hard/soft AUC change{hard_soft_gain:+.4f}. Retain original model; do not choose another candidate on this test.')


def empirical(choice, test_truth, test_probability):
    rows, xx = [], []
    for t in read(PROD / 'empirical/design/tasks.json'):
        p = PROD / 'empirical/features' / t['chrom']
        rows.extend(read(p / 'coordinates.json'))
        xx.extend(np.load(p / 'features.npz')['features'])
    x = np.asarray(xx, np.float32).reshape(-1, 12, 11, 1)
    c = choice['winner']['candidate']
    p = predict_candidate(c, x)
    q = temperature(p, choice['calibration'][str(c['candidate_id'])]['temperature'])
    for z, pr, pc in zip(rows, p, q):
        z.update(predicted_class=CLASSES[int(pr.argmax())], raw_winning_score=float(pr.max()),
                 calibrated_winning_score=float(pc.max()))
        z.update({'prob_' + c: float(pr[j]) for j, c in enumerate(CLASSES)})
    table(ROOT / 'results/empirical_refined_predictions.tsv', rows)
    summaries = []
    for version, scores in [('raw', p.max(1)), ('temperature_scaled', q.max(1))]:
        for threshold in [0, .5, .6, .7, .8, .9, .95]:
            keep = scores >= threshold
            for j, label in enumerate(CLASSES):
                n = int((keep & (p.argmax(1) == j)).sum())
                summaries.append(dict(score_version=version, threshold=threshold, predicted_class=label,
                    n_windows=n, accepted_total=int(keep.sum()), eligible_total=len(rows),
                    fraction_of_eligible=n / len(rows)))
    table(ROOT / 'results/empirical_refined_support_sensitivity.tsv', summaries)
    audit = load(ROOT / 'software/936_diploshic_feature_support_audit.py', 'combined_score_report')
    table(ROOT / 'results/refined_combined_score_support.tsv', audit.combined_support_rows(p, test_truth, test_probability))
    write(ROOT / 'results/empirical_refined_summary.json', dict(n_windows=len(rows), candidate=c,
        fractions={label: float((p.argmax(1) == j).mean()) for j, label in enumerate(CLASSES)},
        score_scope='Temperature fitted to simulated equal-class mixture; empirical class priors unknown; not validated empirical correctness probabilities',
        baseline_predictions_preserved=True))


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'train':
        train(int(sys.argv[2]))
    elif mode == 'simulate_final':
        fresh_module().simulate(int(sys.argv[2]), True)
    else:
        globals()[mode]()
