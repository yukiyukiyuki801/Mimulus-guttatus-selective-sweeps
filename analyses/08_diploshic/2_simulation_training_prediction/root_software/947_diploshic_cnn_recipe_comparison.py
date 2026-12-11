#!/usr/bin/env python3
"""Controlled old-recipe comparison; never replaces the frozen primary classifier."""
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np

BASE = Path(os.environ.get('CH4_BASE', Path.cwd())).resolve()
GROUP = 'north_der_node968'
SPEC = importlib.util.spec_from_file_location('literature_controller', BASE / 'scripts/943_diploshic_literature_training.py')
CONTROL = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CONTROL)
PRIMARY = CONTROL.prod(GROUP)
ROOT = PRIMARY / 'cnn_recipe_comparison_20261101'
SEEDS = [20261031, 20261032, 20261033]


def write(path, value):
    CONTROL.write(path, value)


def hashes():
    paths = [PRIMARY / 'design/contract.json', PRIMARY / 'results/frozen_ensemble.json',
             PRIMARY / 'results/frozen_empirical_probabilities.npz',
             PRIMARY / 'results/empirical_predictions_pending_validation.tsv',
             PRIMARY / 'software/874_diploshic_improvement_train.py']
    for role in ['train', 'early_stop', 'model_selection']:
        paths += sorted((PRIMARY / 'libraries' / role).glob('*'))
    for i in range(1, 4):
        paths += [PRIMARY / 'models' / f'candidate_{i:02d}' / n
                  for n in ['model.json', 'model.weights.h5', 'preprocessing.json']]
    return {str(p.relative_to(BASE)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def verify():
    assert hashes() == CONTROL.read(ROOT / 'design/input_hashes.json'), 'Frozen input changed'
    spec = importlib.util.spec_from_file_location('parallel_fingerprint', BASE / 'scripts/946_diploshic_parallel_empirical.py')
    parallel = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(parallel)
    assert parallel.fingerprint(GROUP) == CONTROL.read(PRIMARY / 'results/empirical_parallel_completion.json')['fingerprint'], 'Empirical feature/model fingerprint changed'


def train(index):
    import tensorflow as tf
    from keras.callbacks import EarlyStopping, ModelCheckpoint
    from tensorflow.keras.preprocessing.image import ImageDataGenerator
    verify()
    d = ROOT / 'models' / f'old_recipe_{index:02d}'
    d.mkdir(exist_ok=True)
    if (d / 'complete.json').exists():
        return
    start = time.monotonic()
    tf.config.threading.set_intra_op_parallelism_threads(4)
    tf.config.threading.set_inter_op_parallelism_threads(1)
    tf.keras.utils.set_random_seed(SEEDS[index - 1])
    reference = CONTROL.module(GROUP)
    cnn = reference.cnn()
    x, y, _ = reference.library('train', '05')
    v, vy, _ = reference.library('early_stop', '05')
    assert np.array_equal(np.bincount(y), np.full(5, 2430))
    assert np.array_equal(np.bincount(vy), np.full(5, 270))
    a = x.reshape(len(x), -1)
    median = np.nanmedian(np.where(np.isfinite(a), a, np.nan), axis=0)
    median[~np.isfinite(median)] = 0
    x = cnn.impute(x, median)
    prep = dict(mean=float(x.mean()), std=float(x.std()), feature_medians=median.tolist(),
                seed=SEEDS[index - 1], class_order=CONTROL.CLASSES)
    write(d / 'preprocessing.json', prep)
    model = cnn.model_architecture()  # Original architecture AND original default Adam.
    (d / 'model.json').write_text(model.to_json())
    tx = cnn.standardize(x, prep['mean'], prep['std'])
    vx = cnn.standardize(cnn.impute(v, median), prep['mean'], prep['std'])
    history = model.fit(ImageDataGenerator(horizontal_flip=True).flow(
        tx, tf.keras.utils.to_categorical(y, 5), batch_size=32, seed=SEEDS[index - 1]),
        validation_data=(vx, tf.keras.utils.to_categorical(vy, 5)), epochs=40, verbose=2,
        callbacks=[EarlyStopping(monitor='val_loss', min_delta=.001, patience=5),
                   ModelCheckpoint(str(d / 'model.weights.h5'), monitor='val_loss',
                                   save_best_only=True, save_weights_only=True)])
    write(d / 'history.json', {k: list(map(float, values)) for k, values in history.history.items()})
    write(d / 'complete.json', dict(state='complete', seed=SEEDS[index - 1],
          seconds=time.monotonic() - start, epochs=len(history.epoch), final_test_read=False))
    verify()


def old_predict(index, x):
    from keras.models import model_from_json
    from keras import backend as K
    d = ROOT / 'models' / f'old_recipe_{index:02d}'
    prep = CONTROL.read(d / 'preprocessing.json')
    cnn = CONTROL.module(GROUP).cnn()
    model = model_from_json((d / 'model.json').read_text())
    model.load_weights(d / 'model.weights.h5')
    p = model.predict(cnn.standardize(cnn.impute(x, np.asarray(prep['feature_medians'])),
                                    prep['mean'], prep['std']), verbose=0)
    K.clear_session()
    return p


def empirical_features():
    xx = []
    for task in CONTROL.read(CONTROL.groot(GROUP) / 'design/chromosomes.json'):
        with np.load(CONTROL.groot(GROUP) / 'features' / task['chrom'] / 'features.npz') as z:
            xx.extend(z['features'])
    return np.asarray(xx, np.float32).reshape(-1, 12, 11, 1)


def strength_reports(role, y, metadata, probabilities):
    reference = CONTROL.module(GROUP)
    strengths = np.asarray([float(r['s']) for r in metadata])
    rows, detailed = [], []
    for name, probability in probabilities.items():
        for lo, hi in [(1e-4, .001), (.001, .01), (.01, np.nextafter(.1, np.inf))]:
            ok = ((strengths >= lo) & (strengths < hi)) | (y == 1)
            yy, pp = y[ok], probability[ok]
            counts = np.bincount(yy, minlength=5)
            assert (counts > 0).all()
            metrics = reference.metrics(yy, pp)
            row = dict(classifier=name, s_lower_inclusive=lo, s_upper_exclusive=hi,
                balanced_accuracy=metrics['balanced_accuracy'], hard_vs_soft_AUC=metrics['hard_vs_soft_AUC'],
                selection_vs_neutral_AUC=metrics['selection_vs_neutral_AUC'])
            for i, label in enumerate(CONTROL.CLASSES):
                row[label + '_n'] = int(counts[i])
                row[label + '_recall'] = metrics['recall'][label]
                row[label + '_precision'] = metrics['precision'][label]
            rows.append(row)
            detailed.append(dict(classifier=name, s_lower_inclusive=lo, s_upper_exclusive=hi,
                metrics=metrics, class_counts=counts.tolist()))
    CONTROL.table(ROOT / 'results' / f'{role}_selection_strength_metrics.tsv', rows)
    write(ROOT / 'results' / f'{role}_selection_strength_metrics.json', dict(
        role=role, results=detailed, new_simulations=0,
        interpretation='Conditional performance of each unchanged broad-prior classifier. Same neutral controls reused in every s bin; not independent extra histories. Correct type rates are recalls; precision depends on the conditional class mixture. No newly trained narrower prior has been validated.'))


def report(final=False):
    verify()
    for i in range(1, 4):
        assert (ROOT / 'models' / f'old_recipe_{i:02d}' / 'complete.json').exists()
    reference = CONTROL.module(GROUP)
    role = 'final_test' if final else 'model_selection'
    if final:
        assert (PRIMARY / 'results/completion.json').exists()
    x, y, meta = reference.library(role, '05')
    learner = CONTROL.learner(GROUP)
    probabilities = {}
    for i in range(1, 4):
        probabilities[f'old_recipe_seed_{SEEDS[i-1]}'] = old_predict(i, x)
        probabilities[f'current_seed_{SEEDS[i-1]}'] = learner.predict_candidate(
            CONTROL.read(PRIMARY / 'design/classifier_tasks.json')[i-1], x)
    probabilities['old_recipe_ensemble'] = np.mean([probabilities[f'old_recipe_seed_{s}'] for s in SEEDS], axis=0)
    probabilities['current_ensemble'] = np.mean([probabilities[f'current_seed_{s}'] for s in SEEDS], axis=0)
    metrics = {k: reference.metrics(y, p) for k, p in probabilities.items()}
    write(ROOT / 'results' / f'{role}_metrics.json', metrics)
    np.savez_compressed(ROOT / 'results' / f'{role}_probabilities.npz', truth=y, **probabilities)
    strength_reports(role, y, meta, probabilities)
    strata = []
    callability = np.asarray([r['actual_min_callable_fraction'] for r in meta])
    for name, p in probabilities.items():
        for lo, hi in [(0, .15), (.15, .25), (.25, .4), (.4, 1.01)]:
            ok = (y == 1) & (callability >= lo) & (callability < hi)
            if not ok.any():
                continue
            strata.append(dict(classifier=name, minimum_callability=lo, maximum_callability=hi,
                 true_neutral_n=int(ok.sum()), **{label: int((p[ok].argmax(1) == i).sum())
                 for i, label in enumerate(CONTROL.CLASSES)}))
    CONTROL.table(ROOT / 'results' / f'{role}_neutral_callability_confusion.tsv', strata)
    if final:
        write(ROOT / 'results/final_completion.json', dict(state='complete', n=len(y),
              current_classifier_replaced=False, automated_selection_by_empirical_fractions=False,
              working_model_user_selected_after_empirical_inspection=(PRIMARY / 'results/preferred_working_classifier.json').exists()))
        preferred_path = PRIMARY / 'results/preferred_working_classifier.json'
        if preferred_path.exists():
            preferred = CONTROL.read(preferred_path)
            if preferred.get('classifier') in metrics:
                preferred.update(state='user_preferred_working_classifier_independent_comparison_complete',
                    independent_comparison_metrics=str(ROOT / 'results/final_test_metrics.json'),
                    independent_test_metrics=metrics[preferred['classifier']],
                    comparison_does_not_establish_empirical_correctness=True, updated_unix=time.time())
                write(preferred_path, preferred)
        return
    empirical = list(csv.DictReader((PRIMARY / 'results/empirical_predictions_pending_validation.tsv').open(), delimiter='\t'))
    e = empirical_features()
    ep = {f'old_recipe_seed_{SEEDS[i-1]}': old_predict(i, e) for i in range(1, 4)}
    ep['old_recipe_ensemble'] = np.mean(list(ep.values()), axis=0)
    for i in range(1, 4):
        ep[f'current_seed_{SEEDS[i-1]}'] = learner.predict_candidate(
            CONTROL.read(PRIMARY / 'design/classifier_tasks.json')[i-1], e)
    with np.load(PRIMARY / 'results/frozen_empirical_probabilities.npz') as z:
        ep['current_ensemble'] = z['probability']
    assert np.allclose(ep['current_ensemble'], np.mean([ep[f'current_seed_{s}'] for s in SEEDS], axis=0), atol=1e-6)
    np.savez_compressed(ROOT / 'results/empirical_probabilities.npz', **ep)
    rows = []
    callable_fraction = np.asarray([float(r['min_callable_fraction']) for r in empirical])
    for name, p in ep.items():
        assert p.shape == (len(empirical), 5) and np.isfinite(p).all()
        for cutoff in [.15, .25, .4]:
            ok = callable_fraction >= cutoff
            for i, label in enumerate(CONTROL.CLASSES):
                assigned = ok & (p.argmax(1) == i)
                rows.append(dict(classifier=name, callability=cutoff, predicted_class=label,
                     n=int(assigned.sum()), denominator=int(ok.sum()), fraction=float(assigned.sum()/ok.sum()),
                     individual_score_ge08=int((assigned & (p[:, i] >= .8)).sum())))
    CONTROL.table(ROOT / 'results/empirical_class_fractions.tsv', rows)
    write(ROOT / 'results/development_completion.json', dict(state='complete', empirical_windows=len(e),
          model_selection_regions=len(y), current_classifier_replaced=False,
          interpretation='Exploratory recipe comparison prompted by empirical pattern; no model selected by desired class fractions. Final comparison scheduled on existing untouched independent test.'))
    verify()
    print(json.dumps({'metrics': metrics, 'empirical': rows}), flush=True)


def prepare():
    assert not ROOT.exists(), 'Comparison already prepared'
    CONTROL.guard(PRIMARY)
    for name in ['design', 'models', 'results', 'logs', 'software']:
        (ROOT / name).mkdir(parents=True, exist_ok=True)
    write(ROOT / 'design/input_hashes.json', hashes())
    write(ROOT / 'design/contract.json', dict(group=GROUP, seeds=SEEDS,
        same_simulations_features_masks_classes_and_splits=True, simulation_submission=False,
        old_recipe=dict(scale='global', Adam_learning_rate=.001, max_epochs=40,
                        early_stopping='val_loss,patience5,min_delta.001', batch_size=32,
                        horizontal_reflection=True, architecture='unchanged installed diPloSHIC'),
        current_recipe=dict(scale='statistic', Adam_learning_rate=.0003, max_epochs=100,
                            early_stopping='val_loss,patience12,min_delta.001', reduce_lr=True),
        prespecified_primary_comparison='seed20261031 old recipe versus same-seed current; three-seed averages and all seeds reported',
        production_classifier_replacement=False, empirical_class_fraction_optimization=False,
        final_test_policy='No final data read during training/development; compare fixed recipes only after original independent report completes'))
    (ROOT / 'README.md').write_text('Controlled CNN training-recipe comparison on the identical frozen northern literature-prior reference.\n'
        'The network architecture did not change. Compare old global scaling/Adam default/max40epochs/patience5 to current per-statistic scaling/lower LR/max100epochs/patience12/LR reduction.\n'
        'Three paired random seeds assess stochastic variation. All empirical class fractions and held-out simulated errors are reported; no desired neutral fraction selects a model.\n'
        'This exploratory branch does not replace primary weights, predictions, contracts or jobs. No new simulations. Independent final comparison follows the existing final report.\n')
    script = ROOT / 'software/run.sbatch'
    script.write_text(f'''#!/bin/bash
#SBATCH --job-name=dshic_recipe_compare
#SBATCH --partition=day,ycga
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
set -euo pipefail
export CH4_BASE={BASE}
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=4 TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=1 TF_CPP_MIN_LOG_LEVEL=2 PYTHONDONTWRITEBYTECODE=1
cd "$CH4_BASE"
{CONTROL.PY} -I -B {BASE}/scripts/947_diploshic_cnn_recipe_comparison.py "$@"
''')
    def submit(args, extra):
        return subprocess.check_output(['sbatch', '--parsable', '--output='+str(ROOT/'logs/%A_%a.out'),
            '--error='+str(ROOT/'logs/%A_%a.err')] + extra + [str(script)] + args, text=True).strip().split(';')[0]
    a = submit(['train'], ['--array=1-3'])
    b = submit(['report'], ['--dependency=afterok:'+a])
    original_report = CONTROL.read(PRIMARY / 'design/final_submission.json')['report']
    c = submit(['final'], ['--dependency=afterok:'+b+':'+original_report])
    write(ROOT / 'design/submission.json', dict(training=a, development_report=b, final_comparison=c,
          original_final_report=original_report, new_simulations=0))
    print(json.dumps(CONTROL.read(ROOT / 'design/submission.json')), flush=True)


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'prepare':
        prepare()
    elif mode == 'train':
        train(int(os.environ.get('SLURM_ARRAY_TASK_ID', sys.argv[2] if len(sys.argv) > 2 else '1')))
    elif mode in ['report', 'final']:
        report(final=mode == 'final')
    else:
        raise ValueError(mode)
