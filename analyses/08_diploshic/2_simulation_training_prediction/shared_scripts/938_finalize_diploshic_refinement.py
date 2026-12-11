#!/usr/bin/env python3
"""Finalize the independent northern classifier comparison and versioned pointers."""
import collections
import csv
import fcntl
import hashlib
import importlib.metadata
import importlib.util
import json
import os
from pathlib import Path
import shutil

import numpy as np

BASE = Path(os.environ.get('CH4_BASE', Path.cwd())).resolve()
PROD = BASE / 'selection_scans/diploshic_native_refit_20261030/production_r10'
ROOT = PROD / 'refinement_20261030'


def write(p, value):
    p = Path(p)
    q = p.with_name(p.name + '.tmp')
    q.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    q.replace(p)


def table(p, rows):
    with Path(p).open('w') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader()
        w.writerows(rows)


def uncertainty():
    from sklearn.metrics import roc_auc_score
    p = ROOT / 'results'
    a = np.load(p / 'fresh_final_prob_00.npz')
    b = np.load(p / 'fresh_final_prob_14.npz')
    y, p0, p1 = a['truth'], a['raw'], b['raw']
    assert np.array_equal(y, b['truth'])
    meta = [r for r in csv.DictReader((p / 'fresh_final_predictions.tsv').open(), delimiter='\t') if r['candidate_id'] == '0']
    assert len(meta) == len(y)
    rng = np.random.default_rng(20261031)
    count = 2000
    delta = (p1.argmax(1) == y).astype(float) - (p0.argmax(1) == y)
    boot, groups = np.zeros(count), {}
    for c in range(5):
        q = {}
        for i, r in enumerate(meta):
            if y[i] == c:
                q.setdefault(int(r['replicate']), []).append(i)
        groups[c] = list(q.values())
        d = np.asarray([delta[z].mean() for z in groups[c]])
        boot += d[rng.integers(0, len(d), size=(count, len(d)))].mean(1) / 5
    use = np.isin(y, [0, 2])
    s0 = p0[:, 0] / (p0[:, 0] + p0[:, 2])
    s1 = p1[:, 0] / (p1[:, 0] + p1[:, 2])
    auc = []
    for _ in range(count):
        indices = np.concatenate([np.concatenate([groups[c][i] for i in rng.integers(0, len(groups[c]), size=len(groups[c]))]) for c in [0, 2]])
        auc.append(roc_auc_score(y[indices] == 0, s1[indices]) - roc_auc_score(y[indices] == 0, s0[indices]))
    result = dict(balanced_accuracy_gain=float(delta.mean()),
        balanced_accuracy_gain_bootstrap95=np.quantile(boot, [.025, .975]).tolist(),
        hard_soft_AUC_gain=float(roc_auc_score(y[use] == 0, s1[use]) - roc_auc_score(y[use] == 0, s0[use])),
        hard_soft_AUC_gain_bootstrap95=np.quantile(auc, [.025, .975]).tolist(), replicates=count,
        method='Paired bootstrap stratified by true class; standing05/20 simulations sharing nuisance quantiles resampled together by replicate family; conditional on declared reference and fixed empirical mask donors. No inference about empirical classification accuracy.')
    write(p / 'paired_improvement_uncertainty.json', result)
    return result


def main():
    result = json.loads((ROOT / 'results/completion.json').read_text())
    assert result['state'] == 'complete' and result['replacement_validated']
    ci = uncertainty()
    reports = []
    for name, key in [('original_model1', 'baseline'), ('refined_three_seed_ensemble', 'frozen_candidate')]:
        r = result[key]
        m, g = r['metrics'], r['grouped_metrics']
        reports.append(dict(model=name, five_class_balanced_accuracy=m['balanced_accuracy'],
            selection_vs_neutral_AUC=m['selection_vs_neutral_AUC'], hard_vs_soft_AUC=m['hard_vs_soft_AUC'],
            hard_recall=m['recall']['hard'], soft_recall=m['recall']['soft'], neutral_recall=m['recall']['neutral'],
            grouped_three_class_accuracy=g['accuracy'], grouped_three_class_balanced_accuracy=g['balanced_accuracy'],
            grouped_hard_recall=g['recall'][0], grouped_soft_recall=g['recall'][1],
            raw_NLL=r['raw_reliability']['NLL'], raw_Brier=r['raw_reliability']['multiclass_Brier'],
            raw_ECE10=r['raw_reliability']['ECE10']))
    table(ROOT / 'results/fresh_final_comparison.tsv', reports)
    empirical = list(csv.DictReader((ROOT / 'results/empirical_refined_predictions.tsv').open(), delimiter='\t'))
    counts = collections.Counter(r['predicted_class'] for r in empirical)
    classes = ['hard', 'soft', 'neutral', 'linkedHard', 'linkedSoft']
    table(ROOT / 'results/empirical_refined_class_fractions.tsv', [dict(predicted_class=c, n_windows=counts[c],
        eligible_windows=len(empirical), fraction=counts[c] / len(empirical)) for c in classes])
    pointer = dict(state='preferred_tested_refinement', group='north_der_node968', kind='three_seed_CNN_ensemble',
        candidate_id=14, members=[4, 5, 6], classifier_root=str(ROOT),
        original_frozen_selection_preserved=True, original_model=1, biological_priors_changed=False,
        empirical_predictions=str(ROOT / 'results/empirical_refined_predictions.tsv'),
        independent_test_reports=str(ROOT / 'results/fresh_final_reports.json'), primary_score_version='raw',
        qualification='Hard/soft AUC gain supported by paired bootstrap; overall accuracy gain modest and its95%interval includes zero. Demographic H/FST/FIS mismatches remain.')
    write(PROD / 'results/current_classifier.json', pointer)
    write(PROD / 'empirical/results/current_model.json', pointer)
    result['uncertainty'] = ci
    result['interpretation'] = pointer['qualification']
    write(ROOT / 'results/completion.json', result)
    shutil.copy2(__file__, ROOT / 'software' / Path(__file__).name)
    write(ROOT / 'design/refinement_implementation_manifest.json', dict(
        software_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (ROOT / 'software').glob('*.py')},
        package_versions={n: importlib.metadata.version(n) for n in ['numpy', 'scikit-learn', 'scikit-allel', 'tensorflow', 'keras']},
        biological_contract_sha256=hashlib.sha256((PROD / 'design/contract.json').read_bytes()).hexdigest()))
    text = f'''## Current northern diPloSHIC refinement results

The preferred tested alternative is the average of three CNNs with training-only per-statistic scaling,slower learning and longer early-stopping patience. Biological priors,demography,masks and132summary features are unchanged. The original model remains a benchmark. Current pointer:`{(PROD/'results/current_classifier.json').relative_to(BASE)}`.

All12training fits and two prespecified ensembles were compared. None passed the initial2percentage-point development screen. A separately recorded development-informed extension froze ensemble14 because its1.87point gain was accompanied by better hard/soft AUC,NLL and Brier;3,500new independent simulations then evaluated that one ensemble and the original model. No empirical label proportions selected the model.

| Metric on the SAME newly seeded common test panel | Original model1 | Refined ensemble |
| --- | ---: | ---: |
| Five-class balanced accuracy | 59.84% | 61.44% |
| Hard versus soft AUC | 0.7679 | 0.8004 |
| Hard+soft versus neutral AUC,excluding linked classes | 0.9548 | 0.9620 |
| Hard recall | 48.8% | 61.0% |
| Soft recall | 65.4% | 55.0% |
| Neutral recall | 92.8% | 93.0% |
| Grouped3class balanced accuracy,summed probabilities | 70.87% | 72.17% |

The overall accuracy point gain is1.60percentage points; paired family-bootstrap95%interval[-0.04,+3.16]points includes zero. Hard/soft AUC gain0.0325 has95%interval[0.0132,0.0518]. Thus the clearest gain is hard/soft ranking,with a recall tradeoff,not a large proven improvement across all five classes. Bootstrap units preserve paired standing05/20 nuisance families,conditional on the chosen priors and fixed masks; these are not empirical accuracy intervals. Original earlier-test57.64%and new-test59.84%refer to different data: use the matched table above for comparison.

Refined empirical classifications among231eligible central50kbwindows:

| Predicted class | Windows | Fraction |
| --- | ---: | ---: |
'''
    for c in classes:
        text += f'| {c} | {counts[c]} | {counts[c]/len(empirical):.2%} |\n'
    text += f'''
Central hard+soft={counts['hard']+counts['soft']}windows({(counts['hard']+counts['soft'])/len(empirical):.2%}). Combined central-sweep scores yield7windows>=0.8 and4>=0.9; individual central hard/soft class scores yield zero>=0.8. On the new held-out test,central-score>=0.9 has39.0%recall and0.2%false positives among true neutral simulations. This separates support for selection from support for its type. Scores are conditional model outputs,not calibrated empirical correctness probabilities. Raw ensemble scores remain primary; temperature scaling was evaluated separately and offered no improvement in fresh-test NLL/ECE. All231windows lie inside the broad input-support envelopes,but this descriptive check does not establish a correct demographic model. H/FST/FIS mismatches and the6633-to231eligibility restriction remain.

Tables and source:`{ROOT.relative_to(BASE)}/results/`: `fresh_final_comparison.tsv`, `fresh_final_threshold_metrics.tsv`, `fresh_final_parameter_strata.tsv`, `paired_improvement_uncertainty.json`, `empirical_refined_class_fractions.tsv`, `empirical_refined_predictions.tsv`, `empirical_refined_support_sensitivity.tsv`, `refined_combined_score_support.tsv`. Main implementations: scripts936–938. Original empirical tables are retained under the parent empirical/results directory; consult current_model.json for the refined table.
'''
    marker = '<!-- CURRENT_NORTH_DIPLOSHIC_REFINEMENT_RESULT -->'
    end = '<!-- /CURRENT_NORTH_DIPLOSHIC_REFINEMENT_RESULT -->'
    with (BASE / 'selection_scans/diploshic_native_groups_20261030/.current_methods.lock').open('a') as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        for name in ['09_hard_soft_sweep_test.md', '20_current_chapter_results_summary.md', '21_progress_report_analysis_inventory.md']:
            p = BASE / name
            s = p.read_text()
            if marker in s:
                a, b = s.index(marker), s.index(end) + len(end)
                s = s[:a] + s[b:]
            p.write_text(marker + '\n' + text + end + '\n\n' + s.lstrip())
    readme = ROOT / 'README.md'
    old = readme.read_text()
    if marker in old:
        a, b = old.index(marker), old.index(end) + len(end)
        old = old[:a] + old[b:]
    readme.write_text(marker + '\n' + text + end + '\n\n' + old.lstrip())
    s = importlib.util.spec_from_file_location('refinement_registry', BASE / 'scripts/931_diploshic_six_group_pipeline.py')
    registry = importlib.util.module_from_spec(s)
    s.loader.exec_module(registry)
    registry.update_registry('north_der_node968', current_classifier_root=str(ROOT),
        current_empirical_predictions=pointer['empirical_predictions'], classifier_refinement_complete=True)
    print(json.dumps(dict(completed=True, preferred_classifier=pointer, uncertainty=ci), indent=2))


if __name__ == '__main__':
    main()
