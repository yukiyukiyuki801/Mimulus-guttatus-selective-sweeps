#!/usr/bin/env python3
"""Independent matched neutral validation for literature rates and broader masks."""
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
ROOT = BASE / 'selection_scans/diploshic_literature_priors_20261030'
NAME = '942_diploshic_literature_selection.py'
GROUPS = ['north_der_node968', 'coast_anc_node997', 'coast_der_node1057', 'north_anc_node672', 'south_anc_node1145_noSCH', 'south_der_node1194']
PY = BASE / 'tools/diploshic_env/bin/python'


def read(p):
    return json.loads(Path(p).read_text())


def write(p, value):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    q = p.with_name(p.name + '.tmp')
    q.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    q.replace(p)


def load(p, name):
    spec = importlib.util.spec_from_file_location(name, p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def path(group):
    return ROOT / 'groups' / group


def digest(d):
    return hashlib.sha256(json.dumps(d, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def batch(group, label, mode, array=None, dependency=None, mem=64, hours=12):
    root = path(group)
    p = root / 'software' / (label + '.sbatch')
    p.write_text(f'''#!/bin/bash
#SBATCH --job-name=dshic_lit_{label}
#SBATCH --partition=day,ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem={mem}G
#SBATCH --time={hours:02d}:00:00
set -euo pipefail
export CH4_BASE={BASE}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export DSHIC_LITERATURE_TIMEOUT={max(1800, hours * 3600 - 300)}
cd "$CH4_BASE"
{PY} -I -B {root}/software/{NAME} {mode} {group}{' "$SLURM_ARRAY_TASK_ID"' if array else ''}
''')
    cmd = ['sbatch', '--parsable', '--output=' + str(root / 'logs' / (label + '_%A_%a.out')),
           '--error=' + str(root / 'logs' / (label + '_%A_%a.err'))]
    if array:
        cmd += ['--array=' + array]
    if dependency:
        cmd += ['--dependency=afterany:' + dependency]
    j = subprocess.check_output(cmd + [str(p)], text=True).strip().split(';')[0]
    with (root / 'design/jobs.jsonl').open('a') as f:
        f.write(json.dumps(dict(job=j, label=label, mode=mode, array=array, dependency=dependency)) + '\n')
    return j


def statistics(group, g, pp, mask, seed):
    st = load(path(group) / 'software/native_statistics.py', 'literature_statistics')
    fs, pp, g, mask = st.project(g, pp, mask)
    z = st.summaries(g, pp, mask, seed)
    den = float(fs[1:20].sum())
    z['rare_fraction'] = float((fs[1] + fs[2] + fs[18] + fs[19]) / den) if den else None
    pops = read(path(group) / 'design/group_profile.json')['locality_populations']
    if sum(len(p['indices']) >= 2 for p in pops) >= 2:
        z.update(st.variance_components(g, pops))
    else:
        z.update(FST=None, FIS=None, A=None, B=None, C=None)
    return z


def start(group):
    root = path(group)
    if (root / 'design/neutral_submission.json').exists():
        return
    shutil.copy2(__file__, root / 'software' / NAME)
    feature = load(root / 'software/941_diploshic_literature_features.py', 'literature_features')
    profile = read(root / 'design/group_profile.json')
    history = read(root / 'results/selected_moments.json')['history']
    if (root / 'design/calibrated_history.json').exists():
        history = read(root / 'design/calibrated_history.json')['history']
    validation_round = read(root / 'design/neutral_validation_round.json')['round'] if (root / 'design/neutral_validation_round.json').exists() else 0
    own = [r for r in read(root / 'design/mask_donors.json') if r['role'] == 'early_stop']
    donors = []
    for lo, hi in [(.15, .25), (.25, .4), (.4, 1.01)]:
        rr = sorted([r for r in own if lo <= r['min_callable_fraction'] < hi],
                    key=lambda r: hashlib.sha256(r['block_id'].encode()).hexdigest())
        donors.extend(rr[:4])
    assert len(donors) >= 6, 'Too few independent validation contexts'
    settings = [dict(setting_id=1, name='map_variable_mu', history=history,
        rate_prior=read(ROOT / 'design/contract.json')['rate_prior'],
        mu_uniform=[7e-9, 2.3e-8], proposed_primary=True)]
    settings.append(dict(settings[0], setting_id=2, name='map_fixed_mu_control', mu_uniform=[1.5e-8, 1.5e-8], proposed_primary=False))
    legacy = Path(profile['run_root']) / 'production_r10/design/background.json'
    if legacy.exists():
        old = read(legacy)
        settings.append(dict(settings[0], setting_id=3, name='previous_low_r_control',
            rate_prior=dict(kind='legacy_upper_truncated_lognormal', mean_parameter=old['r_mean'], natural_log_SD=old['r_log_SD'], upper_multiple=10.),
            proposed_primary=False))
    observed = []
    for i, r in enumerate(donors):
        with np.load(r['path']) as z:
            pp, g, mask = z['positions'], z['genotypes'], np.unpackbits(z['callable_mask_packed'])[:550000].astype(bool)
        pp, g, mask = feature.filter_observations(pp, g, mask)
        observed.append(dict(block=r, statistics=statistics(group, g, pp, mask, 160000000 + i)))
    tasks = []
    for setting in settings:
        for i, donor in enumerate(donors):
            for rep in range(2):
                u = np.random.default_rng(170000000 + GROUPS.index(group) * 1000000 + i * 1000 + rep).uniform(size=2)
                r = feature.rate_from_quantile(u[0], setting)
                mu = float(setting['mu_uniform'][0] + u[1] * np.ptp(setting['mu_uniform']))
                seed = 180000000 + validation_round * 10000000 + GROUPS.index(group) * 1000000 + setting['setting_id'] * 100000 + i * 100 + rep
                tasks.append(dict(task_id=len(tasks) + 1, setting=setting, donor=donor, block_index=i,
                    replicate=rep, seed=seed, mu=mu, r=r,
                    rho=4 * history['reference_diploid_Ne'] * r * 550000))
    write(root / 'design/neutral_settings.json', settings)
    write(root / 'design/neutral_tasks.json', tasks)
    write(root / 'design/observed_validation.json', observed)
    jobs = []
    for lo, hi, mem in [(0, 5000, 32), (5000, 15000, 64), (15000, float('inf'), 128)]:
        ids = [r['task_id'] for r in tasks if lo <= r['rho'] < hi]
        if ids:
            jobs.append(batch(group, f'neutral_{mem}G', 'neutral', array=','.join(map(str, ids)), mem=mem))
    report = batch(group, 'neutral_report', 'report', dependency=':'.join(jobs), mem=12, hours=4)
    write(root / 'design/neutral_submission.json', dict(jobs=jobs, report=report, histories=len(tasks), validation_regions=len(donors), settings=len(settings)))
    print(json.dumps(dict(group=group, neutral_jobs=jobs, report=report, histories=len(tasks))), flush=True)


def neutral(group, task_id, training=False):
    root = path(group)
    t = read(root / 'design' / ('training_calibration_tasks.json' if training else 'neutral_tasks.json'))[task_id - 1]
    d = root / ('training_calibration_runs' if training else 'pilot_runs') / f'case_{task_id:04d}'
    d.mkdir(parents=True, exist_ok=True)
    output = d / 'result.json'
    if output.exists() and read(output)['state'] == 'complete':
        return
    f = load(root / 'software/941_diploshic_literature_features.py', 'neutral_features')
    sim = load(root / 'software/discoal_core.py', 'neutral_simulator')
    with np.load(t['donor']['path']) as z:
        eg = z['genotypes']
        mask = np.unpackbits(z['callable_mask_packed'])[:550000].astype(bool)
        names = z['sample_names']
    cmd = sim.command(t['setting']['history'], len(names), 550000, t['mu'], t['r'], 0, 0, .5)
    rr = sim.execute(cmd, d / 'neutral', t['seed'], int(os.environ.get('DSHIC_LITERATURE_TIMEOUT', '21600')))
    row = dict(state=rr['state'], task=t, seconds=rr['seconds'], command=rr['command'])
    if rr['state'] == 'complete':
        pp, h = sim.parse_ms(d / 'neutral.ms', len(names))
        keep = mask[pp]
        pp, g = pp[keep], h[keep].reshape(-1, len(names), 2)
        g[(eg[np.arange(len(g)) % len(eg)] < 0).any(2)] = -1
        pp, g, mask = f.filter_observations(pp, g, mask)
        row['statistics'] = statistics(group, g, pp, mask, t['seed'] + 17)
        vector = f.vector(pp, g, mask)
        row['features'] = [float(x) if np.isfinite(x) else None for x in vector]
        row['nonfinite_features'] = int((~np.isfinite(vector)).sum())
        row['minimum_callable_fraction_after_missingness'] = float(mask.reshape(11, 50000).mean(1).min())
        (d / 'neutral.ms').unlink()
    write(output, row)


def report(group):
    root = path(group)
    tasks = read(root / 'design/neutral_tasks.json')
    missing = [t['task_id'] for t in tasks if not (root / 'pilot_runs' / f'case_{t["task_id"]:04d}' / 'result.json').exists()
               or read(root / 'pilot_runs' / f'case_{t["task_id"]:04d}' / 'result.json')['state'] != 'complete']
    if missing:
        initial_max = max(32 if tasks[i-1]['rho'] < 5000 else 64 if tasks[i-1]['rho'] < 15000 else 128 for i in missing)
        for mem in [m for m in [128, 256, 512] if m > initial_max]:
            p = root / 'design' / f'neutral_recovery_{mem}.json'
            if not p.exists():
                a = batch(group, f'neutral_recovery_{mem}', 'neutral', array=','.join(map(str, missing)), mem=mem, hours=24)
                b = batch(group, f'neutral_recovery_report_{mem}', 'report', dependency=a, mem=12, hours=4)
                write(p, dict(simulations=a, report=b, tasks=missing, identical_parameters_and_seeds=True))
                return
        write(root / 'results/unresolved_neutral.json', dict(tasks=missing))
        return
    rows = [read(root / 'pilot_runs' / f'case_{t["task_id"]:04d}' / 'result.json') for t in tasks]
    observed = read(root / 'design/observed_validation.json')
    comparisons = []
    for setting in read(root / 'design/neutral_settings.json'):
        subset = [r for r in rows if r['task']['setting']['setting_id'] == setting['setting_id']]
        stats = []
        for key in ['pi', 'rare_fraction', 'LD_0_5000', 'LD_5000_20000', 'LD_20000_100000', 'heterozygosity_per_callable_bp', 'FST', 'FIS']:
            obs, pred = [], []
            for block in observed:
                value = block['statistics'].get(key)
                vals = [r['statistics'].get(key) for r in subset if r['task']['donor']['block_id'] == block['block']['block_id']]
                vals = [x for x in vals if x is not None and np.isfinite(x)]
                if value is not None and np.isfinite(value) and vals:
                    obs.append(value)
                    pred.append(np.mean(vals))
            if obs:
                em, sm = float(np.mean(obs)), float(np.mean(pred))
                tolerance = .20 if key in ['pi', 'rare_fraction'] else .35
                stats.append(dict(statistic=key, observed=em, simulated=sm,
                    relative_difference=sm / em - 1 if em else None, absolute_difference=sm - em,
                    working_tolerance=tolerance, within_tolerance=abs(sm / em - 1) <= tolerance if em else None,
                    independent_observed_blocks=len(obs)))
        seconds = [r['seconds'] for r in subset]
        comparisons.append(dict(setting=setting, statistics=stats,
            mean_seconds=float(np.mean(seconds)), median_seconds=float(np.median(seconds)),
            max_seconds=float(np.max(seconds)), projected17500_region_CPU_hours=float(np.mean(seconds) * 17500 / 3600),
            effective_recombination_mean=load(root / 'software/941_diploshic_literature_features.py', 'rate_mean').effective_r_mean(setting['rate_prior'])))
    write(root / 'results/neutral_comparison.json', comparisons)
    main = comparisons[0]
    core = [r for r in main['statistics'] if r['statistic'] in ['pi', 'rare_fraction']]
    accepted = len(core) == 2 and all(r['within_tolerance'] for r in core)
    record = dict(state='accepted_literature_approximation' if accepted else 'fixed_background_check_outside_tolerance',
        group=group, independent_validation=True, proposed_primary=main, all_settings= comparisons,
        pi_SFS_gate_passed=accepted, LD_H_FST_FIS_reported=True,
        all_demographic_statistics_fit=all(r['within_tolerance'] for r in main['statistics']),
        policy='Primary rate is anchored to literature,not chosen to maximize classifier accuracy. Retain explicit pooled-LD/H/FST/FIS mismatches of the user-authorized one-population approximation.',
        settings_sha256=digest(main['setting']), shared_feature_sha256=hashlib.sha256((root / 'software/941_diploshic_literature_features.py').read_bytes()).hexdigest())
    write(root / 'results/neutral_validation.json', record)
    if not accepted:
        # User clarification: retain the moments history and literature priors.
        # A failed check is reported; it must not trigger automatic Ne/time tuning.
        write(root / 'results/needs_attention.json', dict(
            reason='Fixed moments/literature-prior pi/SFS check outside tolerance; no automatic parameter recalibration or reference submission',
            settings_unchanged=True))
        load(ROOT / 'software/943_diploshic_literature_training.py', 'literature_training').note(group,
            'Fixed moments/literature-prior neutral check outside pi/SFS tolerance; mismatch reported without parameter tuning.')
        return
    if group == GROUPS[0]:
        write(ROOT / 'design/northern_rate_check_ready.json', dict(accepted=True, validation=str(root / 'results/neutral_validation.json')))
        pipeline = load(ROOT / 'software/940_diploshic_literature_pipeline.py', 'broader_group_pipeline')
        for other in GROUPS[1:]:
            if (path(other) / 'results/coverage.json').exists():
                pipeline.launch_moments_inputs(other)
    load(ROOT / 'software/943_diploshic_literature_training.py', 'literature_training').start(group)


if __name__ == '__main__':
    mode, group = sys.argv[1:3]
    if mode == 'neutral':
        neutral(group, int(sys.argv[3]))
    else:
        globals()[mode](group)
