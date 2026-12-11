#!/usr/bin/env python3
"""Diagnose feature support and predictive errors without changing biological priors."""
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import sys

import numpy as np

BASE = Path(os.environ.get('CH4_BASE', Path.cwd())).resolve()
PROD = BASE / 'selection_scans/diploshic_native_refit_20261030/production_r10'
OUT = PROD / 'refinement_20261030'
STATS = ['pi', 'thetaW', 'tajD', 'distVar', 'distSkew', 'distKurt', 'nDiplos',
         'diplo_H1', 'diplo_H12', 'diplo_H2/H1', 'diplo_ZnS', 'diplo_Omega']
CLASSES = ['hard', 'neutral', 'soft', 'linkedSoft', 'linkedHard']


def write(p, d):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    q = p.with_name(p.name + '.tmp')
    q.write_text(json.dumps(d, indent=2, allow_nan=False) + '\n')
    q.replace(p)


def table(p, rows):
    if rows:
        with Path(p).open('w') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
            w.writeheader()
            w.writerows(rows)


def load(p, name):
    s = importlib.util.spec_from_file_location(name, p)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


def combined_support_rows(empirical, truth, predicted):
    """Marginalize five-class scores; retain the actual held-out denominators."""
    groups = {'central_hard_or_soft': [0, 2], 'any_sweep_or_linked': [0, 2, 3, 4],
              'hard_or_linkedHard': [0, 4], 'soft_or_linkedSoft': [2, 3]}
    rows = []
    for name, indices in groups.items():
        es = empirical[:, indices].sum(1)
        ts = predicted[:, indices].sum(1)
        positive = np.isin(truth, indices)
        for cutoff in [.5, .6, .7, .8, .9, .95]:
            called = ts >= cutoff
            rows.append(dict(score_definition=name, cutoff=cutoff,
                empirical_n=int((es >= cutoff).sum()), empirical_eligible=len(empirical),
                empirical_fraction=float((es >= cutoff).mean()),
                test_true_positives=int((called & positive).sum()), test_predicted_positives=int(called.sum()),
                test_positive_n=int(positive.sum()), test_negative_n=int((~positive).sum()),
                test_recall=float(called[positive].mean()), test_FPR_all_other_classes=float(called[~positive].mean()),
                test_FPR_true_neutral=float(called[truth == 1].mean()),
                test_precision_under_simulated_class_mixture=float(positive[called].mean()) if called.any() else None))
    return rows


def baseline_combined_support(prod=PROD):
    prod = Path(prod)
    out = prod / 'refinement_20261030/results'
    empirical = list(csv.DictReader((prod / 'empirical/results/window_predictions.tsv').open(), delimiter='\t'))
    final = [r for r in csv.DictReader((prod / 'results/final_predictions.tsv').open(), delimiter='\t')
             if r['model_id'] == '1' and r['panel'] == 'common']
    e = np.asarray([[float(r['p_' + c]) for c in CLASSES] for r in empirical])
    p = np.asarray([[float(r['prob_' + c]) for c in CLASSES] for r in final])
    y = np.asarray([CLASSES.index(r['true_class']) for r in final])
    table(out / 'baseline_combined_score_support.tsv', combined_support_rows(e, y, p))
    rows = []
    for r, pr in zip(empirical, e):
        central = float(pr[0] + pr[2])
        rows.append(dict(chrom=r['chrom'], target_start0=int(r['target_start0']), target_end0=int(r['target_end0']),
            original_predicted_class=r['predicted_class'], original_class_score=float(r['max_score']),
            central_sweep_score=central, any_sweep_or_linked_score=float(1 - pr[1]),
            hard_or_linkedHard_score=float(pr[0] + pr[4]), soft_or_linkedSoft_score=float(pr[2] + pr[3]),
            soft_fraction_of_central_score=float(pr[2] / central) if central > 0 else None))
    table(out / 'baseline_empirical_combined_scores.tsv', rows)
    return [r for r in combined_support_rows(e, y, p) if r['score_definition'] == 'central_hard_or_soft']


def run(prod=PROD):
    from sklearn.decomposition import PCA
    from sklearn.neighbors import NearestNeighbors
    from scipy.stats import ks_2samp
    global PROD, OUT
    PROD = Path(prod).resolve()
    OUT = PROD / 'refinement_20261030'
    for d in ['software', 'design', 'results', 'logs', 'models']:
        (OUT / d).mkdir(parents=True, exist_ok=True)
    shutil.copy2(__file__, OUT / 'software' / Path(__file__).name)
    h = load(PROD / 'software/924_diploshic_standing_reference.py', 'audit_reference')
    h.ROOT = PROD
    train, ty, tm = h.library('train', '05')
    cal, cy, cm = h.library('model_selection', '05')
    empirical, emeta = [], []
    for t in h.read(PROD / 'empirical/design/tasks.json'):
        p = PROD / 'empirical/features' / t['chrom']
        z = np.load(p / 'features.npz')['features']
        empirical.extend(z)
        emeta.extend(h.read(p / 'coordinates.json'))
    empirical = np.asarray(empirical, float)
    train = train.reshape(-1, 132).astype(float)
    cal = cal.reshape(-1, 132).astype(float)
    prep = h.read(PROD / 'models/model_01/preprocessing.json')
    median = np.asarray(prep['feature_medians'])
    def impute(x):
        return np.where(np.isfinite(x), x, median)
    train, cal, empirical = map(impute, [train, cal, empirical])
    center = train.mean(0)
    scale = np.maximum(train.std(0), 1e-4)
    pca = PCA(n_components=.99, svd_solver='full')
    a = pca.fit_transform((train - center) / scale)
    b = pca.transform((cal - center) / scale)
    e = pca.transform((empirical - center) / scale)
    # Class-specific calibration avoids assuming an empirical class mixture.
    tails = np.empty((len(e), 5))
    distances = np.empty_like(tails)
    class_reports = []
    for j, c in enumerate(CLASSES):
        nn = NearestNeighbors(n_neighbors=5, n_jobs=1).fit(a[ty == j])
        dc = nn.kneighbors(b[cy == j])[0].mean(1)
        de = nn.kneighbors(e)[0].mean(1)
        tails[:, j] = np.asarray([(1 + (dc >= d).sum()) / (1 + len(dc)) for d in de])
        distances[:, j] = de
        class_reports.append(dict(class_name=c, calibration_n=len(dc),
            calibration_distance_median=float(np.median(dc)), calibration_distance_q99=float(np.quantile(dc, .99)),
            empirical_distance_median=float(np.median(de)), empirical_inside_99pct_envelope=int((de <= np.quantile(dc, .99)).sum())))
    lo, hi = np.quantile(train, [.005, .995], axis=0)
    outside = (empirical < lo) | (empirical > hi)
    tmin, tmax = train.min(0), train.max(0)
    outside_range = (empirical < tmin) | (empirical > tmax)
    score_by_key = {(r['chrom'], int(r['target_start0'])): r for r in csv.DictReader(
        (PROD / 'empirical/results/window_predictions.tsv').open(), delimiter='\t')}
    window_rows = []
    for i, r in enumerate(emeta):
        z = score_by_key[(r['chrom'], r['target_start0'])]
        row = dict(chrom=r['chrom'], target_start0=r['target_start0'], target_end0=r['target_end0'],
                   predicted_class=z['predicted_class'], max_score=float(z['max_score']),
                   features_outside_training_range=int(outside_range[i].sum()),
                   features_outside_training_99pct_marginals=int(outside[i].sum()),
                   best_class_distance_tail_rank=float(tails[i].max()),
                   outside_all_class_distance_envelopes_99pct=bool(tails[i].max() < .01))
        row.update({f'distance_tail_rank_{c}': float(tails[i, j]) for j, c in enumerate(CLASSES)})
        window_rows.append(row)
    table(OUT / 'results/empirical_feature_support.tsv', window_rows)
    table(OUT / 'results/class_distance_calibration.tsv', class_reports)
    feature_rows, shape_rows = [], []
    for j, stat in enumerate(STATS):
        sl = slice(j * 11, (j + 1) * 11)
        for w in range(11):
            k = j * 11 + w
            feature_rows.append(dict(statistic=stat, subwindow=w, training_mean=float(train[:, k].mean()),
                empirical_mean=float(empirical[:, k].mean()), training_std=float(train[:, k].std()),
                empirical_std=float(empirical[:, k].std()), empirical_outside_training_range=int(outside_range[:, k].sum()),
                empirical_outside_training_99pct_marginal=int(outside[:, k].sum())))
        # The statistic's normalized mean is constrained; compare spatial contrast.
        x = np.std(train[:, sl], axis=1)
        y = np.std(empirical[:, sl], axis=1)
        neutral = x[ty == 1]
        shape_rows.append(dict(statistic=stat, empirical_contrast_median=float(np.median(y)),
            reference_all_contrast_median=float(np.median(x)), reference_neutral_contrast_median=float(np.median(neutral)),
            descriptive_KS_against_all=float(ks_2samp(x, y).statistic),
            descriptive_KS_against_neutral=float(ks_2samp(neutral, y).statistic),
            empirical_features_outside_training_range=int(outside_range[:, sl].sum()),
            empirical_features_outside_training_99pct_marginals=int(outside[:, sl].sum())))
    table(OUT / 'results/feature_marginal_coverage.tsv', feature_rows)
    table(OUT / 'results/statistic_spatial_contrast.tsv', shape_rows)
    final = [r for r in csv.DictReader((PROD / 'results/final_predictions.tsv').open(), delimiter='\t')
             if r['model_id'] == '1' and r['panel'] == 'common']
    strata = []
    bins = dict(s=[0, .001, .01, .100001], r=[0, 1e-9, 5e-9, 2.8250001e-8],
                tau_4N=[0, .000333333333, .000666666667, .00100001],
                f0=[0, .001, .01, .05, .200001])
    for param, edges in bins.items():
        for c in CLASSES:
            if param == 'f0' and c not in ['soft', 'linkedSoft']:
                continue
            if param in ['s', 'tau_4N'] and c == 'neutral':
                continue
            for left, right in zip(edges[:-1], edges[1:]):
                rr = [z for z in final if z['true_class'] == c and left <= float(z[param]) < right]
                if not rr:
                    continue
                n = len(rr)
                row = dict(parameter=param, lower_inclusive=left, upper_exclusive=right,
                    true_class=c, n=n, correct_fraction=sum(z['predicted_class'] == c for z in rr) / n,
                    median_winning_score=float(np.median([max(float(z['prob_' + v]) for v in CLASSES) for z in rr])))
                row.update({'predicted_' + v: sum(z['predicted_class'] == v for z in rr) / n for v in CLASSES})
                strata.append(row)
    table(OUT / 'results/heldout_parameter_error_strata.tsv', strata)
    n_flag = sum(r['outside_all_class_distance_envelopes_99pct'] for r in window_rows)
    summary = dict(state='complete', group='north_der_node968', empirical_windows=len(e), training_rows=len(a),
        calibration_rows=len(b), PCA_components=int(pca.n_components_), explained_variance=float(pca.explained_variance_ratio_.sum()),
        empirical_outside_all_class_99pct_distance_envelopes=n_flag,
        empirical_with_any_feature_outside_full_training_range=int(outside_range.any(1).sum()),
        median_features_outside_training_99pct_marginals=float(np.median(outside.sum(1))),
        largest_spatial_contrast_shifts=sorted(shape_rows, key=lambda r: r['descriptive_KS_against_all'], reverse=True)[:4],
        support_groups=[dict(group=name, n=len(v), median_best_class_tail_rank=float(np.median([r['best_class_distance_tail_rank'] for r in v])),
                             flagged=sum(r['outside_all_class_distance_envelopes_99pct'] for r in v))
            for name in ['below0.5', 'at_least0.5']
            if (v := [r for r in window_rows if (r['max_score'] < .5) == (name == 'below0.5')])],
        scope='Descriptive input-support audit, not a demographic goodness-of-fit test or an empirical accuracy estimate. Overlapping windows are correlated; no window-independence p-values are used. The empirical class mixture is unknown.',
        preprocessing='Training-only medians, per-column standard deviations floored at1e-4, PCA99%; five-neighbour distances separately by true class, calibrated on300/class independent model-selection histories; empirical labels never used to fit geometry.',
        classifier_next_step='Compare training/optimization alternatives on the same biological reference; select only on model-selection simulations. Prior final tests are now diagnostic; any chosen replacement requires newly seeded final tests.',
        biological_parameters_changed=False, central_sweep_score_support=baseline_combined_support(PROD))
    write(OUT / 'results/feature_audit_summary.json', summary)
    write(OUT / 'design/feature_audit_contract.json', dict(production=str(PROD), biological_contract_sha256=hashlib.sha256((PROD / 'design/contract.json').read_bytes()).hexdigest(),
        classifier_model=1, feature_shape=[12, 11], sources=['https://doi.org/10.1534/g3.118.200262', 'https://doi.org/10.1371/journal.pgen.1011032'],
        method_status='Custom descriptive support diagnostic motivated by simulation-misspecification literature; not a published diPloSHIC inference extension.',
        full_test_used_for_error_diagnosis=True, no_empirical_class_labels_used_for_tuning=True))
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else PROD)
