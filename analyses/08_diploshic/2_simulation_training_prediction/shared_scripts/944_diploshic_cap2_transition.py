#!/usr/bin/env python3
"""User-authorized cap3->cap2 transition with unbiased below-bound reuse."""
import ast
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import time

import numpy as np

BASE = Path.cwd().resolve()
ROOT = BASE / 'selection_scans/diploshic_literature_priors_20261030'
GROUPS = ['north_der_node968', 'coast_anc_node997', 'coast_der_node1057', 'north_anc_node672', 'south_anc_node1145_noSCH', 'south_der_node1194']
MECHS = ['neutral', 'hard', 'linkedHard', 'standing05', 'linkedStanding05']
ROLES = ['train', 'early_stop', 'model_selection', 'final_test']
CAP = 8e-8


def read(p):
    return json.loads(Path(p).read_text())


def write(p, d):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    q = p.with_name(p.name + '.tmp')
    q.write_text(json.dumps(d, indent=2, allow_nan=False) + '\n')
    q.replace(p)


def load(p, name):
    s = importlib.util.spec_from_file_location(name, p)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


def reuse_reference(group, tasks):
    g = ROOT / 'groups' / group
    old = g / 'production_cap3_archive'
    new = g / 'production'
    if not old.exists():
        return
    audit_path = new / 'results/cap2_retained_reference_audit.json'
    task_hash = hashlib.sha256(json.dumps(tasks, sort_keys=True).encode()).hexdigest()
    if audit_path.exists():
        assert read(audit_path)['task_manifest_sha256'] == task_hash
        return
    feature = load(g / 'software/941_diploshic_literature_features.py', 'cap2_features')
    cfg = read(new / 'design/contract.json')
    previous = read(old / 'design/contract.json')
    for key in ['sample_diploids', 'mutation_rate_uniform', 'region_bp', 'target_bp', 's_log_uniform',
                'fixation_age_generations_uniform', 'simulation_seed_offset', 'standing_f0_uniform']:
        assert cfg[key] == previous[key], key
    assert cfg['background']['history'] == previous['background']['history']
    available = {}
    above = 0
    for d in (old / 'runs').glob('case_*'):
        rows = {}
        for name in ['progress.json', 'completion.json']:
            p = d / name
            if p.exists():
                z = read(p)
                z = z['rows'] if isinstance(z, dict) else z
                rows.update({x['replicate']: x for x in z})
        for k, row in rows.items():
            if row['state'] != 'complete':
                continue
            if row['r'] > CAP:
                above += 1
                continue
            available[(row['role'], row['mechanism'], k)] = row
    retained, finished = 0, 0
    for t in tasks:
        d = new / 'runs' / f"case_{t['task_id']:04d}"
        if (d / 'completion.json').exists():
            continue
        rows = []
        for k in t['replicates']:
            key = t['role'], t['mechanism'], k
            if key not in available:
                continue
            row = available[key]
            ri, mi = ROLES.index(t['role']), MECHS.index(t['mechanism'])
            offset = cfg['simulation_seed_offset']
            u = np.random.default_rng(offset + 630000000 + ri * 10000000 + mi * 1000000 + k).uniform(size=8)
            rate = feature.rate_from_quantile(u[0], cfg['background'])
            assert rate == row['r'] and rate <= CAP
            assert row['seed'] == offset + 730000000 + ri * 10000000 + mi * 1000000 + k
            assert np.isclose(row['mu'], 7e-9 + u[7] * 1.6e-8, rtol=1e-14)
            row = dict(row, retained_from_cap3=True, original_rate_within_cap2=True)
            rows.append(row)
        if rows:
            write(d / 'progress.json', rows)
            retained += len(rows)
        if len(rows) == t['count']:
            write(d / 'completion.json', dict(state='complete', task=t, rows=rows))
            finished += 1
    write(audit_path, dict(task_manifest_sha256=task_hash,
        retained_histories=retained, wholly_retained_chunks=finished,
        above_bound_successful_histories_excluded=above,
        all_successful_and_failed_above_bound_draws_remapped=True,
        no_parameter_or_seed_changes_for_retained_histories=True,
        old_reference_root=str(old)))


def prepare():
    archive = ROOT / 'cap3_archive_before_cap2'
    assert not (ROOT / 'design/cap2_transition.json').exists(), 'Transition already prepared'
    for name in ['design', 'software', 'results']:
        shutil.copytree(ROOT / name, archive / name, dirs_exist_ok=True)
    prior = dict(kind='upper_truncated_exponential', mean_parameter=4e-8,
                 upper_multiple=2., retain_below_original_upper_multiple=3.)
    contract = read(ROOT / 'design/contract.json')
    contract['rate_prior'] = prior
    contract['rate_prior_status'] = 'User-selected cap2 adaptation of Aedes exponential family; target parameter4e-8,maximum8e-8,actual mean2.747858858e-8; not a measured Mimulus interval'
    write(ROOT / 'design/contract.json', contract)
    write(ROOT / 'design/cap2_transition.json', dict(
        instruction='User: do that for all', updated_unix=time.time(), groups=GROUPS,
        prior=prior, actual_mean=2.747858858002675e-8,
        mapping='Retain all virtual cap3 draws <=8e-8. For every above-cap virtual draw,transform its conditional tail quantile through the cap2 CDF. This mixture is exactly the cap2 conditional exponential; never clip or filter by simulation success.',
        same_seed_and_other_nuisance_parameters=True, north_first_schedule_unchanged=True))
    names = ['940_diploshic_literature_pipeline.py', '941_diploshic_literature_features.py',
             '942_diploshic_literature_selection.py', '943_diploshic_literature_training.py',
             '944_diploshic_cap2_transition.py']
    for name in names:
        ast.parse((BASE / 'scripts' / name).read_text())
        shutil.copy2(BASE / 'scripts' / name, ROOT / 'software' / name)
    feature = load(ROOT / 'software/941_diploshic_literature_features.py', 'new_features')
    qa = []
    u = (np.arange(20000) + .5) / 20000
    v = np.array([feature.rate_from_quantile(x, dict(rate_prior=prior)) for x in u])
    assert np.all((v > 0) & (v <= CAP))
    assert abs(v.mean() / feature.effective_r_mean(prior) - 1) < .001
    write(ROOT / 'results/cap2_distribution_QA.json', dict(passed=True, quantiles=len(u),
        numeric_mean=float(v.mean()), analytical_mean=feature.effective_r_mean(prior),
        minimum=float(v.min()), maximum=float(v.max()), no_mass_at_cap=True))
    for group in GROUPS:
        g = ROOT / 'groups' / group
        a = g / 'cap3_neutral_archive'
        a.mkdir()
        for name in ['design', 'results', 'software']:
            shutil.copytree(g / name, a / name)
        (g / 'pilot_runs').rename(a / 'pilot_runs')
        (g / 'pilot_runs').mkdir()
        if (g / 'production').exists():
            (g / 'production').rename(g / 'production_cap3_archive')
        for name in names:
            shutil.copy2(BASE / 'scripts' / name, g / 'software' / name)
        for p in list((g / 'design').glob('neutral_recovery*.json')) + [g / 'design/neutral_submission.json']:
            p.unlink(missing_ok=True)
        for name in ['neutral_validation.json', 'neutral_comparison.json', 'needs_attention.json', 'unresolved_neutral.json', 'current_status.json']:
            (g / 'results' / name).unlink(missing_ok=True)
        old_tasks = read(a / 'design/neutral_tasks.json')
        tasks, retained, replaced = [], 0, 0
        settings = {}
        gi = GROUPS.index(group)
        for old_task in old_tasks:
            t = json.loads(json.dumps(old_task))
            if t['setting']['setting_id'] in [1, 2]:
                t['setting']['rate_prior'] = prior
            uu = np.random.default_rng(170000000 + gi * 1000000 + t['block_index'] * 1000 + t['replicate']).uniform(size=2)
            t['r'] = feature.rate_from_quantile(uu[0], t['setting'])
            t['rho'] = 4 * t['setting']['history']['reference_diploid_Ne'] * t['r'] * 550000
            tasks.append(t)
            settings[t['setting']['setting_id']] = t['setting']
            old_dir = a / 'pilot_runs' / f"case_{t['task_id']:04d}"
            output = old_dir / 'result.json'
            if output.exists():
                row = read(output)
                if row['state'] == 'complete' and t['r'] == old_task['r']:
                    row.update(task=t, retained_from_cap3=True)
                    write(g / 'pilot_runs' / old_dir.name / 'result.json', row)
                    retained += 1
            if t['r'] != old_task['r']:
                replaced += 1
        write(g / 'design/neutral_tasks.json', tasks)
        write(g / 'design/neutral_settings.json', list(settings.values()))
        qa.append(dict(group=group, total=len(tasks), neutral_retained=retained,
                       above_cap_draws_remapped=replaced, remaining=len(tasks) - retained))
    write(ROOT / 'results/cap2_transition_audit.json', qa)
    print(json.dumps(qa, indent=2), flush=True)


def submit():
    nc = load(ROOT / 'software/942_diploshic_literature_selection.py', 'neutral_cap2')
    tc = load(ROOT / 'software/943_diploshic_literature_training.py', 'training_cap2')
    for group in GROUPS:
        g = ROOT / 'groups' / group
        if (g / 'design/neutral_submission.json').exists():
            continue
        tasks = read(g / 'design/neutral_tasks.json')
        missing = [t for t in tasks if not (g / 'pilot_runs' / f"case_{t['task_id']:04d}" / 'result.json').exists()]
        buckets = {}
        for t in missing:
            # Preserve resource headroom for histories with previous system kills.
            mem = 32 if t['rho'] < 5000 else 64 if t['rho'] < 15000 else 128
            old = g / 'cap3_neutral_archive/pilot_runs' / f"case_{t['task_id']:04d}" / 'result.json'
            if old.exists() and read(old)['state'] != 'complete':
                mem = max(mem, 256 if any((g / 'cap3_neutral_archive/design').glob('neutral_recovery_256.json')) else 128)
            buckets.setdefault(mem, []).append(t['task_id'])
        jobs = [nc.batch(group, f'cap2_neutral_{mem}G', 'neutral', array=','.join(map(str, ids)), mem=mem, hours=24)
                for mem, ids in sorted(buckets.items())]
        report = nc.batch(group, 'cap2_neutral_report', 'report', dependency=':'.join(jobs) if jobs else None, mem=12, hours=4)
        write(g / 'design/neutral_submission.json', dict(jobs=jobs, report=report,
            histories=len(tasks), retained=len(tasks) - len(missing), cap=CAP))
        tc.note(group, f'Cap2 neutral validation: retained{len(tasks)-len(missing)}matched histories;{len(missing)}pending. Fixed own moments and all other biological priors unchanged.')
        print(group, jobs, report, flush=True)


if __name__ == '__main__':
    import sys
    globals()[sys.argv[1]]()
