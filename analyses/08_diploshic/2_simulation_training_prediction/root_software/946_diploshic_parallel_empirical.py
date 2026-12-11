#!/usr/bin/env python3
"""Predict with the frozen ensemble without reading the unfinished final test."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import time

import numpy as np

BASE = Path.cwd().resolve()


def controller():
    p = BASE / 'scripts/943_diploshic_literature_training.py'
    spec = importlib.util.spec_from_file_location('parallel_controller', p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def fingerprint(group):
    m = controller()
    root = m.prod(group)
    files = [root / 'design/contract.json', root / 'results/frozen_classifier.json']
    for i in [1, 2, 3]:
        d = root / 'models' / f'candidate_{i:02d}'
        files.extend(d / n for n in ['model.json', 'model.weights.h5', 'preprocessing.json'])
    for t in m.read(m.groot(group) / 'design/chromosomes.json'):
        d = m.groot(group) / 'features' / t['chrom']
        files.extend([d / 'features.npz', d / 'coordinates.json'])
    return hashlib.sha256(''.join(str(p) + ':' + hashlib.sha256(p.read_bytes()).hexdigest() for p in files).encode()).hexdigest()


def run(group):
    m = controller()
    root = m.prod(group)
    m.guard(root)
    assert (root / 'results/frozen_classifier.json').exists()
    identity = fingerprint(group)
    status = root / 'results/empirical_parallel_completion.json'
    if status.exists() and m.read(status)['fingerprint'] == identity:
        return
    coordinates, features = [], []
    for task in m.read(m.groot(group) / 'design/chromosomes.json'):
        d = m.groot(group) / 'features' / task['chrom']
        coordinates.extend(m.read(d / 'coordinates.json'))
        with np.load(d / 'features.npz') as z:
            features.extend(z['features'])
    x = np.asarray(features, np.float32).reshape(-1, 12, 11, 1)
    probability = m.predict(group, x)
    rank, support = m.empirical_feature_support(group, x)
    assert fingerprint(group) == identity
    temporary = root / 'results/frozen_empirical_probabilities.tmp.npz'
    np.savez_compressed(temporary, probability=probability, fingerprint=np.asarray(identity))
    temporary.replace(root / 'results/frozen_empirical_probabilities.npz')
    for row, p, distance_rank in zip(coordinates, probability, rank):
        row.update(predicted_class=m.CLASSES[int(p.argmax())], winning_score=float(p.max()),
                   central_sweep_score=float(p[0] + p[2]),
                   best_class_feature_support_rank=float(distance_rank),
                   outside_all_class99pct_feature_envelopes=bool(distance_rank < .01),
                   validation_status='Independent final test pending;frozen-model prediction')
        row.update({'prob_' + c: float(p[i]) for i, c in enumerate(m.CLASSES)})
    m.table(root / 'results/empirical_predictions_pending_validation.tsv', coordinates)
    summary = []
    for cutoff in [.15, .25, .4]:
        eligible = np.asarray([row['min_callable_fraction'] >= cutoff for row in coordinates])
        for threshold in [0, .5, .6, .7, .8, .9, .95, .99]:
            assigned = 0
            for i, label in enumerate(m.CLASSES):
                score = probability[:, 0] + probability[:, 2] if label in ['hard', 'soft'] else probability[:, i]
                ok = eligible & (probability.argmax(1) == i) & (score >= threshold)
                count = int(ok.sum());assigned += count
                summary.append(dict(callability=cutoff, threshold=threshold, predicted_class=label,
                    n_windows=count, eligible=int(eligible.sum()), fraction=count / int(eligible.sum())))
            summary.append(dict(callability=cutoff, threshold=threshold, predicted_class='uncertain_at_threshold',
                n_windows=int(eligible.sum()) - assigned, eligible=int(eligible.sum()),
                fraction=(int(eligible.sum()) - assigned) / int(eligible.sum())))
    m.table(root / 'results/empirical_support_pending_validation.tsv', summary)
    m.write(root / 'results/empirical_feature_support_pending_validation.json', support)
    m.write(status, dict(state='prediction_complete_validation_pending', group=group,
        empirical_windows=len(coordinates), fingerprint=identity, updated_unix=time.time(),
        reads_final_test=False, changes_trained_model=False,
        prediction_table=str(root / 'results/empirical_predictions_pending_validation.tsv')))
    print(json.dumps(m.read(status)), flush=True)


if __name__ == '__main__':
    import sys
    run(sys.argv[1])
