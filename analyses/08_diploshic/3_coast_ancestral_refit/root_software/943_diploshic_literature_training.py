#!/usr/bin/env python3
"""Automatic guarded selection references,ensemble fitting and empirical scans."""
import csv
import ast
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
ROOT = BASE / 'selection_scans/diploshic_coast_anc_moments_refit_20261110/literature_source'
NAME = '943_diploshic_literature_training.py'
PY = BASE / 'tools/diploshic_env/bin/python'
GROUPS = ['north_der_node968', 'coast_anc_node997', 'coast_der_node1057', 'north_anc_node672', 'south_anc_node1145_noSCH', 'south_der_node1194']
CLASSES = ['hard', 'neutral', 'soft', 'linkedSoft', 'linkedHard']
MECHS = ['neutral', 'hard', 'linkedHard', 'standing05', 'linkedStanding05']
COUNTS = dict(train=2430, early_stop=270, model_selection=300, final_test=500)


def read(p):
    return json.loads(Path(p).read_text())


def write(p, value):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    q = p.with_name(p.name + '.tmp')
    q.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    q.replace(p)


def table(p, rows):
    if rows:
        with Path(p).open('w') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', extrasaction='ignore')
            w.writeheader()
            w.writerows(rows)


def load(p, name):
    spec = importlib.util.spec_from_file_location(name, p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def digest(d):
    return hashlib.sha256(json.dumps(d, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def groot(group):
    return ROOT / 'groups' / group


def prod(group):
    return groot(group) / 'production'


def neutral_controller():
    return load(ROOT / 'software/942_diploshic_literature_selection.py', 'literature_neutral')


def note(group, message):
    write(groot(group) / 'results/current_status.json', dict(group=group, status=message, updated_unix=time.time()))
    pipe = load(ROOT / 'software/940_diploshic_literature_pipeline.py', 'literature_pipeline')
    status = []
    for g in GROUPS:
        p = groot(g) / 'results/current_status.json'
        coverage = groot(g) / 'results/coverage.json'
        if p.exists():
            status.append(g + ': ' + read(p)['status'])
        elif (groot(g) / 'design/neutral_submission.json').exists():
            status.append(g + ': own moments fit complete; matched neutral validation and automatic continuation submitted')
        elif (groot(g) / 'moments/design/demography_tasks.json').exists():
            status.append(g + ': own moments fits submitted; automatic neutral validation follows')
        elif coverage.exists():
            status.append(g + ': broader features ready,' + str(read(coverage)['eligible']) + 'eligible windows')
    pipe.note('\n\n'.join(status))


def guard(root):
    root = Path(root)
    cfg = read(root / 'design/contract.json')
    group = cfg['group']
    assert group in GROUPS and root.resolve() == prod(group).resolve()
    assert cfg['background_family'] == 'discoal_literature_single_population'
    contract = read(ROOT / 'design/contract.json')
    assert cfg['literature_contract_sha256'] == digest(contract)
    accepted = read(groot(group) / 'results/neutral_validation.json')
    assert accepted['state'] == 'accepted_literature_approximation' and accepted['independent_validation']
    assert cfg['background'] == accepted['proposed_primary']['setting']
    assert digest(cfg['background']) == accepted['settings_sha256']
    assert cfg['mutation_rate_uniform'] == contract['mutation_rate_uniform'] == [7e-9, 2.3e-8]
    assert cfg['background']['rate_prior'] == contract['rate_prior']
    assert contract['rate_prior']['mean_parameter'] == 4e-8 and contract['rate_prior']['upper_multiple'] == 2
    profile = read(groot(group) / 'design/group_profile.json')
    assert cfg['sample_diploids'] == profile['n_diploid']
    assert all(d['group'] == group for d in read(root / 'design/mask_donors.json'))
    feature_hash = hashlib.sha256((root / 'software/922_diploshic_diversity_refinement.py').read_bytes()).hexdigest()
    assert feature_hash == accepted['shared_feature_sha256']
    manifest = read(root / 'design/implementation_sha256.json')
    for name, expected in manifest['guarded_software'].items():
        assert hashlib.sha256((root / 'software' / name).read_bytes()).hexdigest() == expected
    assert hashlib.sha256(Path(manifest['discoal_binary']).read_bytes()).hexdigest() == manifest['discoal_binary_sha256']
    compat = read(root / 'results/selection_compatibility.json')
    assert compat['state'] == 'complete' and compat['settings_sha256'] == accepted['settings_sha256']
    assert all(r['state'] == 'complete' for r in compat['cases'])
    assert compat['core_sha256'] == hashlib.sha256((root / 'software/873_diploshic_improvement_simulations.py').read_bytes()).hexdigest()
    assert read(root / 'results/shared_feature_QA.json')['passed']
    if compat.get('validation_basis') == 'reused_unchanged_native_implementation':
        verify_compatibility_reuse(group)
    if compat.get('validation_basis') == 'shared_native_program_and_actual_reference_outputs':
        verify_shared_native_program(group)
    return accepted


def verify_shared_native_program(group):
    root = prod(group)
    source = groot('north_der_node968') / 'production_cap3_archive'
    evidence = read(source / 'results/selection_compatibility.json')
    assert evidence['state'] == 'complete' and all(r['state'] == 'complete' for r in evidence['cases'])
    name = '873_diploshic_improvement_simulations.py'
    assert (source / 'software' / name).read_bytes() == (root / 'software' / name).read_bytes()
    assert read(source / 'design/implementation_sha256.json')['discoal_binary_sha256'] == read(root / 'design/implementation_sha256.json')['discoal_binary_sha256']
    cfg = read(root / 'design/contract.json')
    h = cfg['background']['history']
    assert h['reference_diploid_Ne'] > 0
    assert all(e['Ne'] > 0 and e['age_generations'] >= 0 for e in h['backward_epochs'])
    _, sim = module(group).helpers()
    for freq in [0, .01]:
        cmd = sim.command(h, cfg['sample_diploids'], 550000, 1.5e-8, 4e-8,
                          .01, 0, .5, freq, trajectory_N=h['reference_diploid_Ne'])
        assert '-ws' in cmd and '-a' in cmd and '-N' in cmd
        assert ('-f' in cmd) == (freq > 0)
        assert '-p' not in cmd and '-m' not in cmd and '-M' not in cmd
    return evidence


def bind_shared_native_program(group):
    root = prod(group)
    source = verify_shared_native_program(group)
    write(root / 'results/selection_compatibility.json', dict(source,
        settings_sha256=digest(read(root / 'design/background.json')),
        validation_basis='shared_native_program_and_actual_reference_outputs',
        source_record=str(groot('north_der_node968') / 'production_cap3_archive/results/selection_compatibility.json'),
        scope='Shared tested executable and command constructor plus group-specific static checks;not a separately executed four-case test of this group. Each actual reference is checked and technical failures recovered. All reference classes must complete before training.'))
    guard(root)
    launch_reference(group)


def verify_compatibility_reuse(group):
    current = prod(group)
    previous = groot(group) / 'production_cap3_archive'
    old, new = [read(p / 'design/contract.json') for p in [previous, current]]
    assert old['background']['rate_prior']['upper_multiple'] == 3
    assert new['background']['rate_prior']['upper_multiple'] == 2
    for key in (set(old) | set(new)) - {'background', 'literature_contract_sha256'}:
        assert old.get(key) == new.get(key), key
    for key in (set(old['background']) | set(new['background'])) - {'rate_prior'}:
        assert old['background'].get(key) == new['background'].get(key), key
    assert old['background']['rate_prior']['mean_parameter'] == new['background']['rate_prior']['mean_parameter']
    for name in ['873_diploshic_improvement_simulations.py', '874_diploshic_improvement_train.py']:
        assert (previous / 'software' / name).read_bytes() == (current / 'software' / name).read_bytes()
    assert read(previous / 'design/implementation_sha256.json')['discoal_binary_sha256'] == read(current / 'design/implementation_sha256.json')['discoal_binary_sha256']
    def feature_functions(root):
        tree = ast.parse((root / 'software/922_diploshic_diversity_refinement.py').read_text())
        return {n.name: ast.dump(n) for n in tree.body if isinstance(n, ast.FunctionDef) and n.name != 'rate_from_quantile'}
    assert feature_functions(previous) == feature_functions(current)
    source = read(previous / 'results/selection_compatibility.json')
    assert source['state'] == 'complete' and all(r['state'] == 'complete' for r in source['cases'])
    assert read(previous / 'results/shared_feature_QA.json')['passed']
    return source


def reuse_compatibility(group):
    root = prod(group)
    source = verify_compatibility_reuse(group)
    # These archived boundary stress tests are technical evidence,not draws
    # from the new training prior. Their recorded commands remain unchanged.
    record = dict(source, settings_sha256=digest(read(root / 'design/background.json')),
        validation_basis='reused_unchanged_native_implementation',
        source_record=str(groot(group) / 'production_cap3_archive/results/selection_compatibility.json'),
        explanation='Only prior upper support changed; native commands,binary,demography and feature statistics are unchanged. Previous successful stress tests extend beyond the new upper bound; no above-bound history is reused as training/test data.')
    write(root / 'results/selection_compatibility.json', record)
    guard(root)
    launch_reference(group)


def batch(group, label, mode, array=None, dependency=None, mem=32, hours=12, cpus=1, timeout=21600):
    root = prod(group)
    p = root / 'software' / (label + '.sbatch')
    p.write_text(f'''#!/bin/bash
#SBATCH --job-name=dshic_lit_{label}
#SBATCH --partition=day,ycga
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem={mem}G
#SBATCH --time={hours:02d}:00:00
set -euo pipefail
export CH4_BASE={BASE}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS={cpus} MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TF_NUM_INTRAOP_THREADS={cpus} TF_NUM_INTEROP_THREADS=1 TF_CPP_MIN_LOG_LEVEL=2
export DSHIC_STANDING_TIMEOUT={timeout}
export DSHIC_LITERATURE_TIMEOUT={max(timeout, hours * 3600 - 300)}
cd "$CH4_BASE"
{PY} -I -B {root}/software/{NAME} {mode} {group}{' "$SLURM_ARRAY_TASK_ID"' if array else ''}
''')
    cmd = ['sbatch', '--parsable', '--output=' + str(root / 'logs' / (label + '_%A_%a.out')),
           '--error=' + str(root / 'logs' / (label + '_%A_%a.err'))]
    if array:
        cmd += ['--array=' + array]
    if dependency:
        cmd += ['--dependency=afterany:' + str(dependency)]
    j = subprocess.check_output(cmd + [str(p)], text=True).strip().split(';')[0]
    with (root / 'design/jobs.jsonl').open('a') as f:
        f.write(json.dumps(dict(job=j, label=label, mode=mode, array=array, dependency=dependency)) + '\n')
    return j


def module(group):
    m = load(prod(group) / 'software/924_diploshic_standing_reference.py', 'literature_reference')
    m.ROOT = prod(group)
    m.MECHS = MECHS
    m.COUNTS = COUNTS
    m.NAME = NAME
    m.batch = lambda name, mode, array=None, dependency=None, mem=32, hours=12, cpus=1, timeout=21600: batch(
        group, name, mode, array, dependency, mem, hours, cpus, timeout)
    m.note = lambda message: note(group, message)
    return m


def learner(group):
    m = load(prod(group) / 'software/937_diploshic_classifier_refinement.py', 'literature_learner')
    m.PROD = prod(group)
    m.ROOT = prod(group)
    m.reference = lambda root=prod(group): module(group)
    return m


def start(group):
    root = prod(group)
    if selection_held_for_northern_review(group):
        return
    if (root / 'design/compatibility_submission.json').exists():
        return
    accepted = read(groot(group) / 'results/neutral_validation.json')
    assert accepted['state'] == 'accepted_literature_approximation'
    for d in ['design', 'software', 'logs', 'results', 'runs', 'final_runs', 'libraries', 'models']:
        (root / d).mkdir(parents=True, exist_ok=True)
    for name in [NAME, '937_diploshic_classifier_refinement.py']:
        shutil.copy2(ROOT / 'software' / name, root / 'software' / name)
    source = BASE / 'selection_scans/diploshic_native_refit_20261030/production_r10/software'
    for name in ['873_diploshic_improvement_simulations.py', '874_diploshic_improvement_train.py']:
        shutil.copy2(source / name, root / 'software' / name)
    shutil.copy2(groot(group) / 'software/941_diploshic_literature_features.py', root / 'software/922_diploshic_diversity_refinement.py')
    shutil.copy2(groot(group) / 'design/mask_donors.json', root / 'design/mask_donors.json')
    code = (BASE / 'scripts/924_diploshic_standing_reference.py').read_text()
    old = "sd = bg['r_log_SD']; rate = float(bg['r_mean']*np.exp(sd*ndtri(u[0])-sd*sd/2))"
    assert code.count(old) == 1
    code = code.replace(old, 'rate = feature.rate_from_quantile(u[0], bg)')
    old = 'g[(eg[np.arange(len(g)) % len(eg)] < 0).any(2)] = -1'
    assert code.count(old) == 1
    code = code.replace(old, old + '\n            pp, g, mask = feature.filter_observations(pp, g, mask)')
    old = "for k in range(t['first'], t['first']+t['count']):"
    assert code.count(old) == 2  # QA enumeration and the actual simulation loop.
    code = code.replace(old, "for k in t.get('replicates', range(t['first'], t['first']+t['count'])):")
    old = "row['features'] = list(map(float, feature.vector(pp, g, mask)))\n            assert len(row['features']) == 132 and np.isfinite(row['features']).all()"
    assert code.count(old) == 1
    code = code.replace(old, "values = feature.vector(pp, g, mask)\n            assert len(values) == 132\n            row['nonfinite_features'] = int((~np.isfinite(values)).sum())\n            row['features'] = [float(x) if np.isfinite(x) else None for x in values]\n            row['actual_min_callable_fraction'] = float(mask.reshape(11, 50000).mean(1).min())")
    (root / 'software/924_diploshic_standing_reference.py').write_text(code)
    bg = accepted['proposed_primary']['setting']
    profile = read(groot(group) / 'design/group_profile.json')
    cfg = dict(group=group, background_family='discoal_literature_single_population', background=bg,
        literature_contract_sha256=digest(read(ROOT / 'design/contract.json')),
        native_acceptance_path=str(groot(group) / 'results/neutral_validation.json'),
        sample_diploids=profile['n_diploid'], mutation_rate=1.5e-8, mutation_rate_uniform=[7e-9, 2.3e-8],
        region_bp=550000, target_bp=50000, target_subwindow=5, generation_years=1,
        s_log_uniform=[1e-4, .1], standing_f0_uniform=dict(band05=[1e-8, .05]), recurrent_mutation=False,
        fixation_age_generations_uniform=[0, .004 * bg['history']['reference_diploid_Ne']],
        simulation_seed_offset=1000000000 + GROUPS.index(group) * 40000000,
        stratify_linked_positions=True, trajectory_step_error_refinements=[80, 160, 400],
        record_neutral_summaries=True, include_legacy_baseline=False, counts_per_class=COUNTS,
        primary_standing_reference='Aedes f0U(0,.05); olderf0<=.2models remain separate benchmarks,not new primary training',
        features='Shared post-missingness biallelic SNP rule,12normalized summariesx11; raw reference finite/imputed identically at training and application',
        approximation='Pooled one-population history; pi/SFS independently checked; LD/H/FST/FIS mismatches reported rather than retuning map r to pooled LD')
    write(root / 'design/contract.json', cfg)
    write(root / 'design/background.json', bg)
    tasks = [dict(task_id=i, kind='cnn', scale='statistic', seed=seed, learning_rate=.0003,
                  patience=12, max_epochs=100, band='05') for i, seed in enumerate([20261031, 20261032, 20261033], 1)]
    write(root / 'design/classifier_tasks.json', tasks)
    core = load(root / 'software/873_diploshic_improvement_simulations.py', 'guarded_core')
    write(root / 'design/implementation_sha256.json', dict(
        guarded_software={n: hashlib.sha256((root / 'software' / n).read_bytes()).hexdigest() for n in [
            '873_diploshic_improvement_simulations.py', '924_diploshic_standing_reference.py', '922_diploshic_diversity_refinement.py']},
        discoal_binary=str(core.BIN), discoal_binary_sha256=hashlib.sha256(core.BIN.read_bytes()).hexdigest()))
    compatibility(group, feature_only=True)
    write(root / 'design/compatibility_submission.json', dict(
        mode='shared_program_validation_and_integrated_reference_checks', separate_sweep_jobs=0))
    bind_shared_native_program(group)


def compatibility(group, feature_only=False):
    root = prod(group)
    cfg = read(root / 'design/contract.json')
    assert read(groot(group) / 'results/neutral_validation.json')['pi_SFS_gate_passed']
    f, sim = module(group).helpers()
    # Binary VCF decoding and ms decoding must preserve post-missingness features.
    import allel
    rng = np.random.default_rng(2026103101)
    n = cfg['sample_diploids']
    full = rng.binomial(1, .2, size=(550, n, 2)).astype(np.int8)
    pp = np.arange(550, dtype=np.int32) * 1000 + 99
    missing = rng.uniform(size=(550, n)) < .2
    g = full.copy()
    g[missing] = -1
    g[:3] = 0
    p = root / 'results/parity.vcf'
    with p.open('w') as out:
        out.write('##fileformat=VCFv4.2\n##contig=<ID=Chr_test,length=550000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + '\t'.join('S' + str(i) for i in range(n)) + '\n')
        for pos, row in zip(pp, g):
            out.write(f'Chr_test\t{pos+1}\t.\tA\tG\t60\tPASS\t.\tGT\t' + '\t'.join('./.' if (x < 0).any() else f'{x[0]}|{x[1]}' for x in row) + '\n')
    decoded = allel.read_vcf(str(p))['calldata/GT']
    assert np.array_equal(decoded, g)
    ms = root / 'results/parity.ms'
    with ms.open('w') as out:
        out.write(f'discoal {2*n} 1 550000\n1 2\n\n//\nsegsites:550\npositions: ' + ' '.join(format((int(pos)+1.25)/550000, '.17g') for pos in pp) + '\n')
        for hap in full.reshape(550, 2*n).T:
            out.write(''.join(map(str, hap)) + '\n')
    ms_positions, ms_genotypes = sim.parse_ms(ms, n)
    assert np.array_equal(ms_positions, pp)
    ms_genotypes = ms_genotypes.reshape(-1, n, 2)
    ms_genotypes[missing] = -1
    ms_genotypes[:3] = 0
    assert np.array_equal(ms_genotypes, g)
    mask = np.ones(550000, bool)
    pa, ga, ma = f.filter_observations(pp, decoded, mask)
    pb, gb, mb = f.filter_observations(ms_positions, ms_genotypes, mask.copy())
    assert np.array_equal(pa, pb) and np.array_equal(ga, gb) and np.array_equal(ma, mb)
    va, vb = f.vector(pa, ga, ma), f.vector(pb, gb, mb)
    assert np.allclose(va, vb, equal_nan=True)
    dosage = full[:20].sum(2)
    import diploshic.fvTools as fv
    manual = np.corrcoef(dosage) ** 2
    np.fill_diagonal(manual, 0)
    error = float(np.nanmax(np.abs(manual - fv.fast_r2_matrix_diploid(dosage))))
    assert error < 1e-8
    write(root / 'results/shared_feature_QA.json', dict(passed=True, VCF_genotypes_identical=True,
        post_missingness_feature_max_error=float(np.nanmax(np.abs(va - vb))), R_squared_manual_error=error,
        chromosome_cache_parity_checked_at_extraction=True))
    if feature_only:
        return
    cases = []
    for i, (s, freq, mu, rate) in enumerate([(.01, 0, 1.5e-8, 4e-8),
            (1e-4, 0, 7e-9, 8e-8), (.01, .001, 1.5e-8, 4e-8), (.01, .05, 2.3e-8, 8e-8)]):
        stem = root / 'results' / f'compatibility_{i}'
        command = sim.command(cfg['background']['history'], n, 550000, mu, rate, s, 0, .5, freq,
                              trajectory_N=cfg['background']['history']['reference_diploid_Ne'])
        seed = 210000000 + GROUPS.index(group) * 100000 + i
        r = sim.execute(command, stem, seed, int(os.environ.get('DSHIC_LITERATURE_TIMEOUT', '21600')))
        for resolution in [80, 160, 400]:
            if r['state'] == 'simulator_error' and 'trajectory step' in r['stderr'] and 'exceeds total steps' in r['stderr']:
                write(stem.with_name(stem.name + f'_attempt_i{command[command.index("-i")+1]}.json'), r)
                command[command.index('-i') + 1] = str(resolution)
                r = sim.execute(command, stem, seed, int(os.environ.get('DSHIC_LITERATURE_TIMEOUT', '21600')))
        cases.append(r)
        if r['state'] != 'complete':
            write(root / 'results/compatibility_failure.json', dict(cases=cases, same_seed_retry_required=True))
            raise RuntimeError('Native compatibility failure; no reference simulations submitted')
        stem.with_suffix('.ms').unlink()
    write(root / 'results/selection_compatibility.json', dict(state='complete', cases=cases,
        settings_sha256=digest(cfg['background']), core_sha256=hashlib.sha256((root / 'software/873_diploshic_improvement_simulations.py').read_bytes()).hexdigest()))
    guard(root)
    launch_reference(group)


def compatibility_report(group):
    root = prod(group)
    if (root / 'results/selection_compatibility.json').exists() and read(root / 'results/selection_compatibility.json')['state'] == 'complete':
        launch_reference(group)
        return
    for mem in [256, 512]:
        p = root / 'design' / f'compatibility_recovery_{mem}.json'
        if not p.exists():
            a = batch(group, f'compatibility_recovery_{mem}', 'compatibility', mem=mem, hours=24)
            b = batch(group, f'compatibility_report_{mem}', 'compatibility_report', dependency=a, mem=12)
            write(p, dict(compatibility=a, report=b, same_parameters_and_seeds=True))
            return
    note(group, 'Native compatibility has unresolved technical failures; no selection-reference inference is reported.')


def parameter_strata(metadata, probability):
    bins = dict(s=[0, .001, .01, .100001], r=[0, 2e-8, 4e-8, 8e-8, 1.200001e-7],
        mu=[7e-9, 1e-8, 1.5e-8, 2e-8, 2.300001e-8], tau_4N=[0, .000333333333, .000666666667, .00100001],
        f0=[0, .001, .01, .050001])
    pred, rows = probability.argmax(1), []
    for parameter, edges in bins.items():
        for j, label in enumerate(CLASSES):
            if (parameter == 'f0' and label not in ['soft', 'linkedSoft']) or (parameter in ['s', 'tau_4N'] and label == 'neutral'):
                continue
            for left, right in zip(edges[:-1], edges[1:]):
                ok = np.asarray([r['true_class'] == label and left <= float(r[parameter]) < right for r in metadata])
                if not ok.any():
                    continue
                row = dict(parameter=parameter, lower_inclusive=left, upper_exclusive=right, true_class=label,
                           n=int(ok.sum()), recall=float((pred[ok] == j).mean()))
                row.update({'predicted_' + c: float((pred[ok] == i).mean()) for i, c in enumerate(CLASSES)})
                rows.append(row)
    return rows


def tasks_for(group, roles):
    root = prod(group)
    cfg = read(root / 'design/contract.json')
    f = module(group).helpers()[0]
    tasks = []
    for role in roles:
        ri = list(COUNTS).index(role)
        for mi, mech in enumerate(MECHS):
            buckets = {32: [], 64: [], 128: []}
            for k in range(COUNTS[role]):
                u = np.random.default_rng(cfg['simulation_seed_offset'] + 630000000 + ri * 10000000 + mi * 1000000 + k).uniform(size=8)
                r = f.rate_from_quantile(u[0], cfg['background'])
                rho = 4 * cfg['background']['history']['reference_diploid_Ne'] * r * 550000
                mem = 32 if rho < 5000 else 64 if rho < 15000 else 128
                buckets[mem].append(k)
            for mem, indices in buckets.items():
                for start in range(0, len(indices), 20):
                    ids = indices[start:start + 20]
                    tasks.append(dict(task_id=len(tasks) + 1, role=role, mechanism=mech,
                        first=ids[0], count=len(ids), replicates=ids, memory_GB=mem))
    return tasks


def selection_strength_reports(group, y, probability, metadata):
    """Conditional performance, not evidence for a true empirical s prior."""
    m = module(group)
    rows, detailed = [], []
    for left, right in [(1e-4, .001), (.001, .01), (.01, np.nextafter(.1, np.inf))]:
        chosen = np.asarray([z['true_class'] == 'neutral' or left <= float(z['s']) < right for z in metadata])
        yy, pp = y[chosen], probability[chosen]
        counts = np.bincount(yy, minlength=5)
        if not np.all(counts > 0):
            continue
        metrics = m.metrics(yy, pp)
        row = dict(s_lower_inclusive=left, s_upper_exclusive=right,
            selected_regions=int((yy != 1).sum()), shared_neutral_controls=int((yy == 1).sum()),
            balanced_accuracy=metrics['balanced_accuracy'],
            hard_vs_soft_AUC=metrics['hard_vs_soft_AUC'],
            selection_vs_neutral_AUC=metrics['selection_vs_neutral_AUC'])
        for label in CLASSES:
            row[label + '_recall'] = metrics['recall'][label]
            row[label + '_precision'] = metrics['precision'][label]
        rows.append(row)
        detailed.append(dict(s_lower_inclusive=left, s_upper_exclusive=right, metrics=metrics,
            class_counts=counts.tolist(),
            interpretation='Conditional performance of the frozen broad-prior classifier. The same neutral controls are reused across bins;bins are not independent datasets. Precision depends on conditional class mixture. A new prior/model chosen after inspection needs fresh validation.'))
    table(prod(group) / 'results/final_selection_strength_metrics.tsv', rows)
    write(prod(group) / 'results/final_selection_strength_metrics.json', detailed)


def launch_reference(group):
    root = prod(group)
    if selection_held_for_northern_review(group):
        return
    if (root / 'design/reference_submission.json').exists():
        return
    guard(root)
    tasks = tasks_for(group, ['train', 'early_stop', 'model_selection'])
    validate_tasks(group, tasks, ['train', 'early_stop', 'model_selection'])
    write(root / 'design/reference_tasks.json', tasks)
    transition = ROOT / 'design/cap2_transition.json'
    if transition.exists():
        load(BASE / 'scripts/944_diploshic_cap2_transition.py', 'cap2_transition').reuse_reference(group, tasks)
    jobs = []
    for mem in [32, 64, 128]:
        ids = [t['task_id'] for t in tasks if t['memory_GB'] == mem
               and not (root / 'runs' / f"case_{t['task_id']:04d}" / 'completion.json').exists()]
        if ids:
            jobs.append(batch(group, f'reference_{mem}G', 'simulate', array=','.join(map(str, ids)), mem=mem, hours=24))
    report = batch(group, 'reference_report', 'reference_report', dependency=':'.join(jobs) if jobs else None, mem=12)
    write(root / 'design/reference_submission.json', dict(simulation=jobs, report=report, independent_histories=15000))
    note(group, 'Native hard/standing and shared-feature checks passed;15,000primary-reference histories are running with rate-aware memory requests. Automatic training,new tests and broader empirical prediction follow.')


def selection_held_for_northern_review(group):
    schedule = ROOT / 'design/northern_first_schedule.json'
    if not schedule.exists():
        return False
    policy = read(schedule)
    held = policy.get('await_northern_review', False) and group != policy['priority_group']
    if held:
        note(group, 'Neutral comparison retained; selection-reference expansion held until the northern-derived end-to-end results are reviewed. No biological parameters changed.')
    return held


def reference_report(group):
    m = module(group)
    if not m.collect():
        return
    write(prod(group) / 'results/actual_reference_execution_validation.json', dict(
        state='complete', group=group, independent_histories=15000, mechanisms=MECHS,
        validation='All prescribed references completed with valid simulator output and matched feature extraction;technical failures retried before this report. This is execution validation,not classifier accuracy.'))
    p = prod(group) / 'design/training_submission.json'
    if p.exists():
        return
    a = batch(group, 'train', 'train', array='1-3', mem=8, cpus=4, hours=6)
    b = batch(group, 'freeze', 'freeze', dependency=a, mem=12, cpus=4)
    write(p, dict(training=a, freeze=b))


def validate_tasks(group, tasks, roles):
    """Check region identity coverage before submitting chunked simulation jobs."""
    seen = set()
    for i, task in enumerate(tasks, 1):
        assert task['task_id'] == i
        assert task['count'] == len(task['replicates'])
        for k in task['replicates']:
            key = (task['role'], task['mechanism'], k)
            assert key not in seen
            seen.add(key)
    expected = {(role, mech, k) for role in roles for mech in MECHS for k in range(COUNTS[role])}
    assert seen == expected
    write(prod(group) / 'results' / ('final_task_QA.json' if roles == ['final_test'] else 'reference_task_QA.json'),
        dict(passed=True, independent_histories=len(seen), task_chunks=len(tasks),
             roles=roles, no_missing_or_duplicate_histories=True))


def train(group, task):
    guard(prod(group))
    assert read(prod(group) / 'results/actual_reference_execution_validation.json')['state'] == 'complete'
    learner(group).train(task)


def predict(group, x):
    algo = learner(group)
    return algo.predict_candidate(dict(kind='ensemble', members=[1, 2, 3], candidate_id=1), x)


def empirical_now(group):
    load(BASE / 'scripts/946_diploshic_parallel_empirical.py', 'parallel_empirical').run(group)


def start_empirical_parallel(group):
    root = prod(group)
    p = root / 'design/empirical_parallel_submission.json'
    if not p.exists():
        j = batch(group, 'empirical_parallel', 'empirical_now', mem=8, cpus=4, hours=2)
        write(p, dict(job=j, independent_final_test_dependency=False, model_frozen=True))


def empirical_feature_support(group, empirical):
    from sklearn.decomposition import PCA
    from sklearn.neighbors import NearestNeighbors
    m = module(group)
    x, y, _ = m.library('train', '05')
    v, vy, _ = m.library('model_selection', '05')
    x, v, empirical = [np.asarray(z, float).reshape(-1, 132) for z in [x, v, empirical]]
    med = np.nanmedian(np.where(np.isfinite(x), x, np.nan), axis=0)
    med[~np.isfinite(med)] = 0
    x, v, empirical = [np.where(np.isfinite(z), z, med) for z in [x, v, empirical]]
    mean, scale = x.mean(0), np.maximum(x.std(0), 1e-4)
    pca = PCA(n_components=.99, svd_solver='full')
    a = pca.fit_transform((x - mean) / scale)
    b, e = pca.transform((v - mean) / scale), pca.transform((empirical - mean) / scale)
    tails = np.zeros((len(e), 5))
    for c in range(5):
        nn = NearestNeighbors(n_neighbors=5, n_jobs=1).fit(a[y == c])
        calibration = nn.kneighbors(b[vy == c])[0].mean(1)
        distance = nn.kneighbors(e)[0].mean(1)
        tails[:, c] = [(1 + (calibration >= d).sum()) / (1 + len(calibration)) for d in distance]
    return tails.max(1), dict(PCA_components=int(pca.n_components_), empirical_regions=len(e),
        outside_all_class99pct_envelopes=int((tails.max(1) < .01).sum()),
        interpretation='Descriptive class-specific nearest-neighbour support ranks,not empirical label probabilities or proof of demographic fit; geometry fit on training only and distances calibrated on independent model-selection simulations.')


def freeze(group):
    root = prod(group)
    missing = [i for i in [1, 2, 3] if not (root / 'models' / f'candidate_{i:02d}' / 'complete.json').exists()]
    if missing:
        p = root / 'design/training_recovery.json'
        if p.exists():
            raise RuntimeError('Unresolved technical training failure')
        a = batch(group, 'train_recovery', 'train', array=','.join(map(str, missing)), mem=16, cpus=4, hours=24)
        b = batch(group, 'freeze_recovery', 'freeze', dependency=a, mem=12, cpus=4)
        write(p, dict(training=a, freeze=b, tasks=missing))
        return
    m = module(group)
    x, y, _ = m.library('model_selection', '05')
    p = predict(group, x)
    write(root / 'results/frozen_ensemble.json', dict(members=[1, 2, 3], weights=[1 / 3] * 3,
        model_selection_metrics=m.metrics(y, p), rule='Prespecified equal average of3same-prior CNNs; no selection by empirical class fractions',
        fresh_test_not_yet_generated=True, primary_standing_f0_max=.05))
    start_empirical_parallel(group)
    tasks = tasks_for(group, ['final_test'])
    validate_tasks(group, tasks, ['final_test'])
    write(root / 'design/final_tasks.json', tasks)
    jobs = []
    for mem in [32, 64, 128]:
        ids = [t['task_id'] for t in tasks if t['memory_GB'] == mem]
        if ids:
            jobs.append(batch(group, f'final_{mem}G', 'simulate_final', array=','.join(map(str, ids)), mem=mem, hours=24))
    report = batch(group, 'final_report', 'final_report', dependency=':'.join(jobs), mem=16, cpus=4)
    write(root / 'design/final_submission.json', dict(simulation=jobs, report=report, independent_histories=2500))
    note(group, 'Three-seed CNN ensemble frozen;2,500new final histories are running. No empirical classifier change has been made yet.')


def final_report(group):
    root = prod(group)
    m = module(group)
    if not m.collect(True):
        return
    x, y, meta = m.library('final_test', '05')
    p = predict(group, x)
    metrics = m.metrics(y, p)
    grouped = learner(group).combined_metrics(y, p)
    records = []
    donors = {r['task_id']: r for r in read(root / 'design/mask_donors.json')}
    for z, pr in zip(meta, p):
        records.append(dict(**z, mask_min_callable_fraction=donors[z['mask_bank_id']]['min_callable_fraction'],
            predicted_class=CLASSES[int(pr.argmax())], **{'prob_' + c: float(pr[i]) for i, c in enumerate(CLASSES)}))
    table(root / 'results/final_predictions.tsv', records)
    write(root / 'results/final_metrics.json', dict(five_class=metrics, grouped_three_class=grouped,
        score_reliability=learner(group).reliability(y, p), biological_scope='Conditional on this literature-prior single-population approximation'))
    strata = []
    for lo, hi in [(0, .15), (.15, .25), (.25, .4), (.4, 1.01)]:
        ok = np.asarray([lo <= r.get('actual_min_callable_fraction', r['mask_min_callable_fraction']) < hi for r in records])
        if not ok.any():
            continue
        for i, c in enumerate(CLASSES):
            true = ok & (y == i)
            called = ok & (p.argmax(1) == i)
            strata.append(dict(minimum_callability_lower=lo, upper=hi, class_name=c,
                test_regions=int(ok.sum()), true_class_n=int(true.sum()), predicted_n=int(called.sum()),
                recall=float((p.argmax(1)[true] == i).mean()) if true.any() else None,
                precision=float((y[called] == i).mean()) if called.any() else None))
    table(root / 'results/final_callability_strata.tsv', strata)
    table(root / 'results/final_parameter_strata.tsv', parameter_strata(meta, p))
    selection_strength_reports(group, y, p, meta)
    table(root / 'results/final_score_thresholds.tsv', learner(group).threshold_metrics(1, y, p, 'raw'))
    # Apply only the newly matched features; never predict on old signed-R files.
    coords, xx = [], []
    for task in read(groot(group) / 'design/chromosomes.json'):
        directory = groot(group) / 'features' / task['chrom']
        coords.extend(read(directory / 'coordinates.json'))
        xx.extend(np.load(directory / 'features.npz')['features'])
    cached = root / 'results/frozen_empirical_probabilities.npz'
    if cached.exists():
        parallel = load(BASE / 'scripts/946_diploshic_parallel_empirical.py', 'parallel_cache')
        with np.load(cached) as z:
            assert str(z['fingerprint']) == parallel.fingerprint(group)
            ep = z['probability'].copy()
        assert len(ep) == len(coords)
    else:
        ep = predict(group, np.asarray(xx, np.float32).reshape(-1, 12, 11, 1))
    support, support_report = empirical_feature_support(group, np.asarray(xx, np.float32))
    write(root / 'results/empirical_feature_support.json', support_report)
    for r, pr, rank in zip(coords, ep, support):
        r.update(predicted_class=CLASSES[int(pr.argmax())], winning_score=float(pr.max()), central_sweep_score=float(pr[0] + pr[2]))
        r.update(best_class_feature_support_rank=float(rank), outside_all_class99pct_feature_envelopes=bool(rank < .01))
        r.update({'prob_' + c: float(pr[i]) for i, c in enumerate(CLASSES)})
    table(root / 'results/empirical_predictions.tsv', coords)
    summaries = []
    for cut in [.15, .25, .4]:
        ok = np.asarray([r['min_callable_fraction'] >= cut for r in coords])
        for threshold in [0, .5, .6, .7, .8, .9, .95, .99]:
            # Aedes central selection support: hard+soft,not winning-type score.
            central = ep[:, 0] + ep[:, 2]
            selected = np.isin(ep.argmax(1), [0, 2])
            assigned = 0
            for i, c in enumerate(CLASSES):
                keep = ok & (ep.argmax(1) == i)
                if c in ['hard', 'soft']:
                    keep &= central >= threshold
                else:
                    keep &= ep.max(1) >= threshold
                summaries.append(dict(minimum_callability=cut, score_threshold=threshold, predicted_class=c,
                    n_windows=int(keep.sum()), eligible=int(ok.sum()), fraction_of_eligible=float(keep.sum() / ok.sum()) if ok.any() else None,
                    score_definition='P(hard)+P(soft)for central sweeps; winning-class score for neutral/linked'))
                assigned += int(keep.sum())
            summaries.append(dict(minimum_callability=cut, score_threshold=threshold, predicted_class='uncertain_at_threshold',
                n_windows=int(ok.sum()) - assigned, eligible=int(ok.sum()),
                fraction_of_eligible=float((int(ok.sum()) - assigned) / ok.sum()) if ok.any() else None,
                score_definition='Windows below the requested score remain unassigned,not reassigned neutral'))
    table(root / 'results/empirical_class_support_and_callability.tsv', summaries)
    audit = load(BASE / 'scripts/936_diploshic_feature_support_audit.py', 'combined_support')
    table(root / 'results/empirical_combined_support.tsv', audit.combined_support_rows(ep, y, p))
    shared_sites = read(ROOT / 'design/shared_eligible_contexts.json')
    common = []
    for cutoff, sites in shared_sites.items():
        keys = {(r['chrom'], r['target_start0']) for r in sites}
        ok = np.asarray([(r['chrom'], r['target_start0']) in keys for r in coords])
        for j, label in enumerate(CLASSES):
            common.append(dict(minimum_callability=float(cutoff), common_six_group_windows=int(ok.sum()),
                predicted_class=label, n_windows=int((ok & (ep.argmax(1) == j)).sum()),
                fraction=float((ep.argmax(1)[ok] == j).mean()) if ok.any() else None))
    table(root / 'results/empirical_shared_six_group_fractions.tsv', common)
    write(root / 'results/completion.json', dict(state='complete', group=group, independent_final_regions=2500,
        empirical_regions=len(coords), metrics=metrics, grouped_metrics=grouped,
        prior_coverage_branch=True, old_results_preserved=True, true_empirical_accuracy_unknown=True))
    note(group, f'Completed15,000reference+2,500fresh test histories and broader empirical classification of{len(coords)}windows. Five-class balanced accuracy{metrics["balanced_accuracy"]:.1%};selection AUC{metrics["selection_vs_neutral_AUC"]:.4f}. Per-callability errors,support thresholds and parameter strata are saved; demographic mismatches remain explicit.')


def neutral_refine(group):
    root = groot(group)
    if (root / 'design/training_calibration_submission.json').exists():
        write(root / 'results/needs_attention.json', dict(reason='pi/SFS validation still outside tolerances after one independent training-only Ne calibration; selection has not started'))
        return
    nc = neutral_controller()
    primary = read(root / 'design/neutral_settings.json')[0]
    donors = [r for r in read(root / 'design/mask_donors.json') if r['role'] == 'train'][:16]
    tasks, observed = [], []
    f = load(root / 'software/941_diploshic_literature_features.py', 'calibration_features')
    for i, donor in enumerate(donors):
        with np.load(donor['path']) as z:
            pp, g, mask = z['positions'], z['genotypes'], np.unpackbits(z['callable_mask_packed'])[:550000].astype(bool)
        observed.append(dict(block=donor, statistics=nc.statistics(group, g, pp, mask, 610000000 + i)))
        u = np.random.default_rng(600000000 + GROUPS.index(group) * 100000 + i).uniform(size=2)
        for rep in range(2):
            uu = u if rep == 0 else 1 - u
            tasks.append(dict(task_id=len(tasks) + 1, setting=primary, donor=donor, block_index=i, replicate=rep,
                seed=620000000 + GROUPS.index(group) * 100000 + i * 100 + rep,
                mu=float(7e-9 + uu[1] * 1.6e-8), r=f.rate_from_quantile(uu[0], primary)))
    write(root / 'design/training_calibration_tasks.json', tasks)
    write(root / 'design/training_calibration_observed.json', observed)
    # The production directory exists only to host generic continuation scripts.
    for d in ['software', 'logs', 'design', 'results']:
        (prod(group) / d).mkdir(parents=True, exist_ok=True)
    shutil.copy2(ROOT / 'software' / NAME, prod(group) / 'software' / NAME)
    a = batch(group, 'training_neutral_calibration', 'neutral_train', array='1-' + str(len(tasks)), mem=128)
    b = batch(group, 'training_neutral_calibration_report', 'calibration_report', dependency=a, mem=12)
    write(root / 'design/training_calibration_submission.json', dict(simulation=a, report=b, only_training_alleles_used=True))


def neutral_train(group, index):
    neutral_controller().neutral(group, index, training=True)


def calibration_report(group):
    root = groot(group)
    rows = [read(p) for p in (root / 'training_calibration_runs').glob('*/result.json')]
    tasks = read(root / 'design/training_calibration_tasks.json')
    good = {r['task']['task_id'] for r in rows if r['state'] == 'complete'}
    missing = [t['task_id'] for t in tasks if t['task_id'] not in good]
    if missing:
        for mem in [256, 512]:
            target = root / 'design' / f'calibration_recovery_{mem}.json'
            if not target.exists():
                a = batch(group, f'calibration_recovery_{mem}', 'neutral_train', array=','.join(map(str, missing)), mem=mem, hours=24, timeout=86100)
                b = batch(group, f'calibration_report_{mem}', 'calibration_report', dependency=a, mem=12)
                write(target, dict(simulation=a, report=b, same_parameters_and_seeds=True, tasks=missing))
                return
        note(group, 'Training-only neutral calibration has unresolved technical histories; selection has not started.')
        return
    observed = read(root / 'design/training_calibration_observed.json')
    em, sm = [], []
    for r in observed:
        em.append(r['statistics']['pi'])
        sm.append(np.mean([z['statistics']['pi'] for z in rows if z['task']['donor']['block_id'] == r['block']['block_id']]))
    scale = float(np.mean(em) / np.mean(sm))
    assert .5 <= scale <= 2, 'Training-only calibration requires more than a twofold shift; do not silently proceed'
    history = read(root / 'results/selected_moments.json')['history']
    history = json.loads(json.dumps(history))
    history['reference_diploid_Ne'] *= scale
    history['moments_root_diploid_Ne'] *= scale
    for epoch in history['backward_epochs']:
        epoch['Ne'] *= scale
        epoch['age_generations'] *= scale
    write(root / 'design/calibrated_history.json', dict(history=history, multiplier=scale,
        basis='Training-only matched-neutral pi; all Ne and epoch ages jointly scaled to retain fitted SFS shape; mutation mean and map r unchanged'))
    for name in ['neutral_submission.json', 'neutral_tasks.json', 'neutral_settings.json', 'observed_validation.json']:
        p = root / 'design' / name
        p.rename(p.with_name('before_calibration_' + name))
    (root / 'pilot_runs').rename(root / 'pilot_runs_before_calibration')
    (root / 'pilot_runs').mkdir()
    write(root / 'design/neutral_validation_round.json', dict(round=1))
    neutral_controller().start(group)


if __name__ == '__main__':
    mode, group = sys.argv[1:3]
    if mode == 'simulate':
        module(group).simulate(int(sys.argv[3]), False)
    elif mode == 'simulate_final':
        module(group).simulate(int(sys.argv[3]), True)
    elif mode in ['train', 'neutral_train']:
        globals()[mode](group, int(sys.argv[3]))
    else:
        globals()[mode](group)
