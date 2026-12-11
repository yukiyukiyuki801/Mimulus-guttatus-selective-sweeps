#!/usr/bin/env python3
"""Broader matched masks and literature-anchored rates, isolated from old runs."""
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
ROOT = BASE / 'selection_scans/diploshic_literature_priors_20261030'
NAME = '940_diploshic_literature_pipeline.py'
DPY = BASE / 'tools/diploshic_env/bin/python'
VPY = BASE / 'tools/slim_origin_env/bin/python'
MPY = BASE / 'tools/coast_demography_env/bin/python'
GROUPS = ['north_der_node968', 'coast_anc_node997', 'coast_der_node1057', 'north_anc_node672', 'south_anc_node1145_noSCH', 'south_der_node1194']
NORTH = GROUPS[0]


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
    spec = importlib.util.spec_from_file_location(name, p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def group_root(group):
    assert group in GROUPS
    return ROOT / 'groups' / group


def shared(group):
    return load(group_root(group) / 'software/941_diploshic_literature_features.py', 'literature_features')


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def batch(group, label, mode, array=None, dependency=None, python=DPY, cpus=1, mem=8, hours=6):
    root = group_root(group)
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
cd "$CH4_BASE"
{python} -I -B {root}/software/{NAME} {mode} {group}{' "$SLURM_ARRAY_TASK_ID"' if array else ''}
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


def prepare():
    assert not (ROOT / 'design/submission.json').exists(), 'Already prepared'
    for d in ['design', 'software', 'results', 'literature']:
        (ROOT / d).mkdir(parents=True, exist_ok=True)
    for name in [NAME, '941_diploshic_literature_features.py']:
        shutil.copy2(BASE / 'scripts' / name, ROOT / 'software' / name)
    write(ROOT / 'design/contract.json', dict(
        analysis='New isolated literature-prior and broader-callability comparison', groups=GROUPS,
        old_runs_preserved=True, region_bp=550000, target_bp=50000, feature_count=132,
        features='All12diploid diPloSHIC summaries; no additional features required to reproduce Aedes classifier',
        minimum_callable_per_subwindow=.15, stricter_sensitivity_per_subwindow=.25,
        minimum_called_diploid_fraction_per_SNP=.5, SNP_quality_filters_changed=False,
        shared_post_missingness_polymorphism_filter=True,
        mutation_rate_uniform=[7e-9, 2.3e-8], mutation_rate_mean=1.5e-8,
        mutation_bounds_status='Analyst-chosen locus variation around the published Mimulus assumption; lower endpoint covers discussed plant alternative,not an estimated Mimulus CI',
        rate_prior=dict(kind='upper_truncated_exponential', mean_parameter=4e-8, upper_multiple=2., retain_below_original_upper_multiple=3.),
        rate_prior_status='Aedes distribution family anchored to Lovell2025 whole-genome Mimulus map mean; mathematical mean after truncation is lower; not a measured per-clade map',
        s_log_uniform=[1e-4, .1], standing_f0=[1e-8, .05], alternative_f0=[1e-8, .2],
        tau_4N_uniform=[0, .001], generation_years=1,
        demography='Fresh own-group folded genomic-background SFS moments fits on new matched masks; never FSC,SMC,paired histories or fourfold-only SFS',
        first_selection_group=NORTH, other_groups='Extract broader features/masks for all6now; fit and simulate after the northern computational/observation check',
        independent_roles='Whole1Mb physical blocks; donor contexts cannot overlap across roles. Selection fitting does not use empirical sweep labels.',
        citations=dict(Aedes='https://doi.org/10.1093/molbev/msag068', author_code='https://github.com/SchriderLab/Detecting_Selection_Aedes_Aegypti_2026',
            statistics='https://doi.org/10.1534/g3.118.200262', mutation='https://doi.org/10.1371/journal.pgen.1004410', recombination='https://doi.org/10.1111/1755-0998.70012')))
    jobs = []
    all_tasks = list(csv.DictReader((BASE / 'selection_scans/diploshic_550kb_all_masked_models/tables/fvec_tasks.tsv').open(), delimiter='\t'))
    for gi, group in enumerate(GROUPS):
        root = group_root(group)
        for d in ['design', 'software', 'logs', 'results', 'features', 'banks', 'moments/design', 'moments/results', 'moments/demography', 'pilot_runs']:
            (root / d).mkdir(parents=True, exist_ok=True)
        profile = read(BASE / 'selection_scans/diploshic_native_groups_20261030/profiles' / (group + '.json'))
        write(root / 'design/group_profile.json', profile)
        tasks = [r for r in all_tasks if r['group_id'] == group]
        assert len(tasks) == 14
        write(root / 'design/chromosomes.json', tasks)
        for name in [NAME, '941_diploshic_literature_features.py', '871_diploshic_single_clade_moments.py']:
            shutil.copy2(BASE / 'scripts' / name, root / 'software' / name)
        shutil.copy2(BASE / 'selection_scans/diploshic_native_refit_20261030/software/native_statistics.py', root / 'software/native_statistics.py')
        shutil.copy2(BASE / 'selection_scans/diploshic_native_refit_20261030/production_r10/software/922_diploshic_diversity_refinement.py', root / 'software/original_feature_vector.py')
        shutil.copy2(BASE / 'selection_scans/diploshic_native_refit_20261030/production_r10/software/873_diploshic_improvement_simulations.py', root / 'software/discoal_core.py')
        a = batch(group, 'broad_features', 'extract', array='1-14')
        b = batch(group, 'coverage_report', 'coverage_report', dependency=a)
        write(root / 'design/submission.json', dict(extraction=a, report=b))
        jobs.append(dict(group=group, extraction=a, report=b))
    write(ROOT / 'design/submission.json', dict(groups=jobs))
    note('Broader matched empirical extraction submitted for all6groups; northern moments/refit and literature-prior neutral tests follow automatically. Current benchmark predictions remain unchanged.')
    print(json.dumps(jobs, indent=2), flush=True)


def observations(group, task_id):
    import gzip
    from cyvcf2 import VCF
    root = group_root(group)
    t = read(root / 'design/chromosomes.json')[task_id - 1]
    profile = read(root / 'design/group_profile.json')
    chrom, length, names = t['chrom'], int(t['chrom_len']), profile['sample_names']
    out = root / 'features' / chrom
    out.mkdir(exist_ok=True)
    mask = np.ones(length, bool)
    bed = BASE / f'smcpp_runs/smcpp_six_focal_variant_mask/mask/by_chr/six_focal.{chrom}.snpable_plus_failed_variants.mask.bed.gz'
    with gzip.open(bed, 'rt') as f:
        for line in f:
            c, a, b = line.split()[:3]
            if c == chrom:
                mask[max(0, int(a)):min(length, int(b))] = False
    v = VCF(t['vcf'], samples=names)
    ix = [v.samples.index(n) for n in names]
    pp, gg, seen, duplicates = [], [], set(), set()
    for z in v(chrom):
        p = z.POS - 1
        assert 0 <= p < length
        if p in seen:
            duplicates.add(p)
        seen.add(p)
        if len(z.REF) != 1 or len(z.ALT) != 1 or len(z.ALT[0]) != 1:
            mask[p] = False
            continue
        g = np.asarray(z.genotypes, np.int16)[ix, :2].astype(np.int8)
        valid = ((g >= 0) & (g <= 1)).all(1)
        k, n = int(np.where(valid[:, None], g, 0).sum()), 2 * int(valid.sum())
        if valid.mean() < .5 or k == 0 or k == n:
            mask[p] = False
            continue
        pp.append(p)
        gg.append(g)
    v.close()
    if duplicates:
        mask[np.asarray(list(duplicates), np.int64)] = False
    pp = np.asarray(pp, np.int32)
    g = np.asarray(gg, np.int8).reshape(-1, len(names), 2)
    keep = mask[pp]
    pp, g = pp[keep], g[keep]
    assert len(np.unique(pp)) == len(pp) and np.all(np.diff(pp) > 0)
    np.savez_compressed(out / 'observations.npz', positions=pp, genotypes=g, mask_packed=np.packbits(mask), sample_names=np.asarray(names))
    write(out / 'observations.json', dict(length=length, variants=len(pp), duplicate_coordinates_masked=len(duplicates),
        source_vcf=t['vcf'], source_size_bytes=Path(t['vcf']).stat().st_size, source_mtime_ns=Path(t['vcf']).stat().st_mtime_ns,
        mask_sha256=sha(bed), genotype_sample_order_sha256=hashlib.sha256('\n'.join(names).encode()).hexdigest()))


def block_role(chrom, block):
    h = int(hashlib.sha256(f'dshic-observation:{chrom}:{block}'.encode()).hexdigest()[:12], 16)
    role = ['train', 'validation', 'final_test'][h % 3]
    if role == 'validation':
        h = int(hashlib.sha256(f'dshic-valsplit:{chrom}:{block}'.encode()).hexdigest()[:12], 16)
        role = ['early_stop', 'model_selection'][h % 2]
    return role


def extract(group, task_id):
    root, start = group_root(group), time.monotonic()
    t = read(root / 'design/chromosomes.json')[task_id - 1]
    chrom, length = t['chrom'], int(t['chrom_len'])
    out = root / 'features' / chrom
    out.mkdir(exist_ok=True)
    if (out / 'complete.json').exists():
        return
    if not (out / 'observations.json').exists() or not (out / 'observations.npz').exists():
        subprocess.run([str(VPY), '-I', '-B', str(Path(__file__).resolve()), 'observations', group, str(task_id)], check=True)
    obs = read(out / 'observations.json')
    z = np.load(out / 'observations.npz')
    pp, g, names = z['positions'], z['genotypes'], z['sample_names']
    mask = np.unpackbits(z['mask_packed'])[:length].astype(bool)
    f = shared(group)
    pp, g, mask = f.filter_observations(pp, g, mask)
    n_bins = length // 50000
    fractions = mask[:n_bins * 50000].reshape(n_bins, 50000).mean(1)
    raw = f.raw_subwindows(pp, g, mask)
    np.savez_compressed(out / 'raw_subwindow_statistics.npz', statistics=raw, callable_fractions=fractions)
    coords, vectors = [], []
    for j in range(n_bins - 10):
        minimum = float(fractions[j:j + 11].min())
        if minimum < .15:
            continue
        a, b = j * 50000, (j + 11) * 50000
        left, right = np.searchsorted(pp, [a, b])
        coords.append(dict(group=group, chrom=chrom, context_start0=a, context_end0=b,
            target_start0=a + 250000, target_end0=a + 300000, min_callable_fraction=minimum,
            total_callable_fraction=float(fractions[j:j + 11].mean()), SNPs=int(right - left), subwindow_index=j))
        vectors.append(f.normalize(raw[:, j:j + 11]))
    vectors = np.asarray(vectors, np.float32).reshape(-1, 132)
    # Verify that whole-chromosome caching preserves the original region feature.
    original = load(root / 'software/original_feature_vector.py', 'original_region_features')
    errors = []
    for i in sorted(set(np.linspace(0, len(coords) - 1, min(5, len(coords)), dtype=int).tolist())) if coords else []:
        r = coords[i]
        a, b = r['context_start0'], r['context_end0']
        left, right = np.searchsorted(pp, [a, b])
        exact = original.vector(pp[left:right] - a, g[left:right], mask[a:b])
        finite = np.isfinite(exact) & np.isfinite(vectors[i])
        assert np.array_equal(np.isfinite(exact), np.isfinite(vectors[i]))
        error = float(np.max(np.abs(exact[finite] - vectors[i, finite]))) if finite.any() else 0.
        assert error < 1e-6, ('Chromosome cache changes features', chrom, a, error)
        errors.append(error)
    bankdir = root / 'banks' / chrom
    bankdir.mkdir(exist_ok=True)
    chosen, used = [], set()
    for r in sorted(coords, key=lambda r: hashlib.sha256(f'{group}:{chrom}:{r["context_start0"]}'.encode()).hexdigest()):
        a, b = r['context_start0'], r['context_end0']
        blocks = list(range(a // 1000000, (b - 1) // 1000000 + 1))
        roles = {block_role(chrom, k) for k in blocks}
        block = (a + 250000) // 1000000
        if len(roles) != 1 or block in used or any(a < q['end0'] and b > q['start0'] for q in chosen):
            continue
        task = task_id * 10000 + len(chosen) + 1
        path = bankdir / f'bank_{task:06d}.npz'
        left, right = np.searchsorted(pp, [a, b])
        np.savez_compressed(path, positions=pp[left:right] - a, genotypes=g[left:right],
            callable_mask_packed=np.packbits(mask[a:b]), sample_names=names)
        chosen.append(dict(task_id=task, group=group, role=next(iter(roles)), chrom=chrom, start0=a, end0=b,
            block_id=f'{chrom}:{block}', overlapped_blocks=blocks, min_callable_fraction=r['min_callable_fraction'], path=str(path)))
        used.add(block)
    write(out / 'coordinates.json', coords)
    write(out / 'donors.json', chosen)
    np.savez_compressed(out / 'features.npz', features=vectors)
    write(out / 'complete.json', dict(state='complete', **obs, eligible=len(coords),
        candidates=n_bins - 10, sensitivity25=int(sum(r['min_callable_fraction'] >= .25 for r in coords)),
        sensitivity40=int(sum(r['min_callable_fraction'] >= .4 for r in coords)), mask_donors=len(chosen),
        cache_parity_max_error=max(errors, default=0.), nonfinite_features=int((~np.isfinite(vectors)).sum()), seconds=time.monotonic() - start))
    (out / 'observations.npz').unlink()
    print(group, chrom, 'eligible', len(coords), 'donors', len(chosen), flush=True)


def coverage_report(group):
    from collections import Counter
    root = group_root(group)
    missing = [i for i, t in enumerate(read(root / 'design/chromosomes.json'), 1) if not (root / 'features' / t['chrom'] / 'complete.json').exists()]
    if missing:
        p = root / 'design/extraction_recovery.json'
        if not p.exists():
            a = batch(group, 'features_recovery', 'extract', array=','.join(map(str, missing)), mem=16, hours=12)
            b = batch(group, 'coverage_recovery', 'coverage_report', dependency=a)
            write(p, dict(extraction=a, report=b, tasks=missing))
            return
        raise RuntimeError(f'Unresolved extraction: {group} {missing}')
    reports = [read(root / 'features' / t['chrom'] / 'complete.json') for t in read(root / 'design/chromosomes.json')]
    donors = [r for t in read(root / 'design/chromosomes.json') for r in read(root / 'features' / t['chrom'] / 'donors.json')]
    assert all(sum(r['role'] == role for r in donors) >= 3 for role in ['train', 'early_stop', 'model_selection', 'final_test'])
    for a in donors:
        for b in donors:
            if a['role'] != b['role'] and a['chrom'] == b['chrom']:
                assert a['end0'] <= b['start0'] or b['end0'] <= a['start0']
    write(root / 'design/mask_donors.json', donors)
    write(root / 'results/coverage.json', dict(state='complete', group=group, eligible=sum(r['eligible'] for r in reports),
        candidates=sum(r['candidates'] for r in reports), sensitivity25=sum(r['sensitivity25'] for r in reports),
        sensitivity40=sum(r['sensitivity40'] for r in reports), mask_donors=Counter(r['role'] for r in donors),
        chromosome_parity_checks_passed=True, selection_predictions_made=False))
    aggregate_coverage()
    if group == NORTH or (ROOT / 'design/northern_rate_check_ready.json').exists():
        launch_moments_inputs(group)
    print((root / 'results/coverage.json').read_text(), flush=True)


def launch_moments_inputs(group):
    p = group_root(group) / 'design/moments_input_submission.json'
    if p.exists():
        return
    a = batch(group, 'moments_inputs', 'moments_inputs', python=MPY)
    write(p, dict(job=a))


def aggregate_coverage():
    if not all((group_root(g) / 'results/coverage.json').exists() for g in GROUPS):
        return
    summaries = [read(group_root(g) / 'results/coverage.json') for g in GROUPS]
    table(ROOT / 'results/six_group_window_coverage.tsv', [dict(group=r['group'], candidate_contexts=r['candidates'],
        eligible15=r['eligible'], eligible25=r['sensitivity25'], eligible40=r['sensitivity40']) for r in summaries])
    coordinates = {g: [r for t in read(group_root(g) / 'design/chromosomes.json')
                      for r in read(group_root(g) / 'features' / t['chrom'] / 'coordinates.json')] for g in GROUPS}
    common = {}
    for cutoff in [.15, .25, .4]:
        sets = [{(r['chrom'], r['target_start0'], r['target_end0']) for r in coordinates[g]
                 if r['min_callable_fraction'] >= cutoff} for g in GROUPS]
        sites = set.intersection(*sets)
        common[str(cutoff)] = [dict(chrom=c, target_start0=a, target_end0=b) for c, a, b in sorted(sites)]
    write(ROOT / 'design/shared_eligible_contexts.json', common)


def moments_inputs(group):
    import moments
    root = group_root(group)
    if (root / 'design/moments_submission.json').exists():
        return
    st = load(root / 'software/native_statistics.py', 'sfs_projection')
    donors = read(root / 'design/mask_donors.json')
    dest = root / 'moments/demography' / group
    dest.mkdir(parents=True, exist_ok=True)
    lengths = {}
    for role, filename in [('train', 'fit.fs'), ('early_stop', 'heldout.fs')]:
        fs, length = np.zeros(21), 0
        for r in donors:
            if r['role'] != role:
                continue
            with np.load(r['path']) as z:
                p, g, mask = z['positions'], z['genotypes'], np.unpackbits(z['callable_mask_packed'])[:550000].astype(bool)
            a, _, _, m = st.project(g, p, mask)
            fs += a
            length += int(m.sum())
        moments.Spectrum(fs, pop_ids=[group]).fold().to_file(str(dest / filename))
        lengths[role] = length
    profile = read(root / 'design/group_profile.json')
    write(dest / 'input_provenance.json', dict(group=group, n_diploid=profile['n_diploid'], projected_haploids=20,
        mutation_rate=1.5e-8, generation_years=1, fit_callable_bp=lengths['train'], heldout_callable_bp=lengths['early_stop'],
        source_site_class='Random independent genomic background mask donors,not true-neutral labels; no MAF/fourfold restriction; train physical blocks fit,early-stop physical blocks held out; old sweep predictions never used',
        mean_rate_sets_demographic_time_scale=True))
    tasks = [dict(task_id=1, group=group, model='constant', start=1)]
    for model in ['two_epoch', 'three_epoch']:
        for k in range(1, 13):
            tasks.append(dict(task_id=len(tasks) + 1, group=group, model=model, start=k))
    write(root / 'moments/design/demography_tasks.json', tasks)
    a = batch(group, 'own_moments', 'fit', array='1-' + str(len(tasks)), python=MPY, mem=4)
    b = batch(group, 'moments_report', 'moments_report', dependency=a)
    write(root / 'design/moments_submission.json', dict(fits=a, report=b))


def fit(group, index):
    root = group_root(group)
    m = load(root / 'software/871_diploshic_single_clade_moments.py', 'own_group_moments')
    m.ROOT = root / 'moments'
    m.run(index)


def moments_report(group):
    root = group_root(group)
    rows = [read(p) for p in (root / 'moments/demography' / group).glob('*/start_*/result.json')]
    eligible = [r for r in rows if r['state'] == 'complete' and r['optimizer_converged'] and abs(r['dt_halving_ll_change']) <= 2]
    assert eligible, 'No stable own-group moments fit'
    best = max(eligible, key=lambda r: r['fit_poisson_ll'] - len(r['parameters']) - 1)
    write(root / 'results/selected_moments.json', dict(group=group, fit=best, history=best['history'],
        criterion='Training composite AIC; numerical stability check; held-out SFS likelihood reported independently', other_group_history_used=False))
    # Installed before this stage runs; the next controller owns neutral tests,
    # compatibility,full references,training and independent application.
    next_stage = load(ROOT / 'software/942_diploshic_literature_selection.py', 'literature_selection')
    next_stage.start(group)


def note(message):
    import fcntl
    write(ROOT / 'results/current_status.json', dict(status=message, updated_unix=time.time()))
    marker, end = '<!-- DIPLOSHIC_LITERATURE_PIPELINE_20261030 -->', '<!-- /DIPLOSHIC_LITERATURE_PIPELINE_20261030 -->'
    text = f'''## New literature-prior and broader-coverage diPloSHIC branch

{message}

LATEST scheduling improvement: empirical predictions begin as soon as the three-seed classifier is frozen,in parallel with the2,500fresh final-test simulations. The prediction job never reads unfinished final-test data or changes classifier weights. It writes empirical_predictions_pending_validation.tsv and threshold summaries,and caches probabilities with exact model/input fingerprints. Final reporting reuses matching cached probabilities and adds the independent performance results. Pending validation is explicit;empirical class fractions are not used to retune the frozen model. This supersedes the earlier sequential prediction scheduling below.

Selection-strength reporting: the frozen classifier's fresh final panel is evaluated separately for s1e-4..1e-3,1e-3..1e-2 and1e-2..0.1. Report five-class balanced accuracy,hard/soft precision and recall,confusion matrices,hard-versus-soft AUC and selection-versus-neutral AUC. Each selected bin is compared to the same neutral controls;those repeated controls are not independent extra simulations and precision reflects each bin's class composition. Files:final_selection_strength_metrics.tsv/json alongside existing parameter-stratum reports. These are conditional results of the broad-prior classifier. They can motivate a subsequent s-prior comparison,but do not validate a newly trained narrow-prior model without fresh testing.

LATEST execution policy31October2026: no repeated standalone four-case sweep suite per group. The shared native discoal executable/command constructor was already exercised successfully on hard and standing cases,including boundary stress tests. Reuse this software evidence with explicit provenance; perform only fast group-specific command/observation-feature checks before references. Group-specific output and numerical failures are assessed within the actual reference simulations,with same-draw recovery. All15,000reference histories must complete before training is unlocked. This supersedes the separate compatibility-stage scheduling described below;it does not waive independent classifier testing or neutral-model comparisons. The duplicate northern cap2 suite was stopped;the northern cap2 reference has resumed.

LATEST rate instruction31October2026: apply cap2 to ALL SIX groups and every primary neutral/hard/soft/linked training and test role. Draw from the exponential with mean parameter4e-8,conditioned on0<r<=8e-8;actual mean2.747858858e-8. This supersedes the historical cap3 settings mentioned below. Retain completed below-bound draws exactly; remap EVERY original above-bound draw,successful or failed,using its conditional tail quantile into the new distribution. Do not clip at the bound or keep only successful draws. Mutation,s,standing frequency,fixation age,moments histories,samples,masks and features are unchanged. Original cap3 contracts/results are archived; fresh cap2 neutral comparisons gate selection/training. Preserved below-bound histories form part of those comparisons,with explicit provenance. North derived remains the first end-to-end group; other groups' primary selection expansion remains held for northern review. Transition methods/audits:design/cap2_transition.json,results/cap2_transition_audit.json and results/cap2_distribution_QA.json;script944_diploshic_cap2_transition.py.

LATEST scheduling clarification31October2026: finish the northern-derived group end to end first,including independent accuracy/AUC,hard-soft confusion,support scores and broader-window empirical predictions. The other five groups may finish their already submitted neutral comparisons and technical recovery,but do not expand their selection references before northern review. This sequencing supersedes the all-six immediate selection expansion described below; each group's own demographic adequacy and independent classifier evaluation remain necessary. The northern training settings and biological priors are unchanged. See design/northern_first_schedule.json.

Recombination-source recheck31October2026: the Lovell linkage-map conversion4cM/Mb=4e-8per bp per generation is correct. That study used crosses among Iron Mountain lines,not maps from the six focal groups; it reports arm and pericentromeric averages6.2e-8 and2.3e-9. The exponential shape and3xcap transfer the Aedes simulation family rather than a fitted Mimulus map distribution. Thus4e-8is a defensible physical anchor,not a demonstrated optimal effective rate for pooled samples. Native command scaling is rho=4*own_diploid_Ne*r*550000,with no extra100-fold conversion. Under the SAME fresh northern moments history and broader observation masks,the completed low-rate control(mean parameter2.825e-9,bounded lognormal) has pi/SFS differences-0.1%/-5.7% and LD differences+14.1%/-4.7%/-19.5%; the physical-map prior has pi/SFS-2.2%/-5.5% and LD-45.1%/-56.3%/-51.6%. This supports better observed LD agreement for the lower effective-rate approximation,not a physical recombination estimate or proof of the true demographic model. Do not claim the map-anchored classifier is empirically better before final testing. Keep the northern literature-prior benchmark running and the other selection references held; no biological rate changes were made during this audit. The local simulator already contains current-upstream dynamic-memory improvements in discoal.h and activeSegment.c,so the cited recent memory optimization is not an uninstalled fix.

Parameter policy clarified31October2026: each group keeps its selected moments history fixed; mutation/recombination vary only through draws from the declared literature-anchored priors. The48/72neutral histories are replicated checks and separate rate controls,not an optimization search. No automatic Ne/epoch rescaling follows a failed check. If primary pi/SFS falls outside the working tolerance,record it without silently tuning parameters; existing reference submission gates remain in place. Technical recovery retains identical parameters/seeds.

Automatic continuation confirmed31October2026 for all six groups: neutral comparison and same-draw technical recovery -> native hard/standing sweep and observation-feature compatibility ->15,000reference histories/group ->three separately seeded CNNs ->freeze their equal-weight ensemble ->2,500fresh final histories/group ->accuracy/AUC/error-stratum tables ->empirical classification and support/callability tables. Each group trains its own classifier. Later jobs are submitted by dependency callbacks when their inputs finish; they are not all queued before input validation. A scientific adequacy failure is reported without hidden refitting,while technical failures use same-draw recovery.

Northern training improvement reused for all six new classifiers: per-statistic rather than one global feature scaling,Adam learning rate3e-4,up to100epochs,validation-loss early stopping with patience12,learning-rate reduction,and averaging three independent CNN initializations. Scaling/imputation are learned only from the training reference; horizontal reflection augments the existing simulations. On the OLD fixed-prior/mask northern independent panel,the tested refinement improved five-class balanced accuracy59.84%->61.44%,hard-versus-soft AUC0.7679->0.8004,and selection-versus-neutral AUC0.9548->0.9620. Hard recall rose48.8%->61.0%,while soft recall fell65.4%->55.0%;the overall accuracy gain was modest and its bootstrap interval included zero. These are old-branch benchmarks,not measured performance of the new literature-prior classifiers.

Root:`{ROOT.relative_to(BASE)}`. Published Aedes/default diPloSHIC12statistics retained:pi,thetaW,TajimaD,genotype-distance variance/skewness/kurtosis,distinct multilocus genotypes,diploidH1/H12/H2-over-H1,mean genotypicR_squared andOmega. These are132features across11subwindows; no extra feature is required by the Aedes paper. Maintain shared corrected R_squared and explicitly identical post-missingness SNP filters for empirical and simulated data.

Keep550kbcontexts/central50kbtargets. Broader eligibility requires>=15%callable in EACH subwindow and>=50%valid diploid genotypes/SNP,retaining existing upstream mapping/QUAL/depth masks and excluding duplicate/non-simple records. This is an explicitly conservative adaptation of the Aedes extraction-cutoff0/post-scan85%-masked procedure,not its exact code. Report>=25%and>=40%subsets separately and test errors by callability stratum. Extract broad features and independent physical-block mask donors for all6groups; start northern validation first to check computational feasibility before scaling selection simulations.

New proposed mutation rate U(7e-9,2.3e-8),mean1.5e-8/site/generation. The mean follows the Mimulus assumption in[Brandvain etal.2014](https://doi.org/10.1371/journal.pgen.1004410); lower endpoint covers their discussed7e-9 plant alternative; upper endpoint and uniform locus-variation shape are analyst choices,not a measured Mimulus interval. Recombination now uses a true upper-truncated exponential with mean parameter4e-8 and upper bound8e-8; actual mean2.74786e-8. This follows the[Aedes variation family](https://doi.org/10.1093/molbev/msag068)anchored to the~4cM/Mb whole-genome Mimulus map in[Lovell etal.2025](https://doi.org/10.1111/1755-0998.70012),with the user-selected2xcap instead of the paper's3xcap. It represents uncertainty/heterogeneity,not a clade-specific measured map. No silent return to fitted-lowr if physical-rate simulations disagree with pooled LD.

Fresh own-clade moments histories use random genomic-background banks under the new masks,folded20haploid SFS,meanmu1.5e-8,and constant/two-/three-epoch models selected by training composite AIC with numerical checks. Held-out background likelihood and matched neutral pi/SFS/LD/H/FST/FIS remain diagnostics. Genomic backgrounds are not gold-standard neutral labels. No SMC,FSC,paired histories or fourfold-only fit is substituted. Existing approved single-population-approximation limitations remain explicit. The original models/predictions remain untouched.

All training and empirical application require matching observation masks,technical parity/native-sweep compatibility checks,and new independent simulated testing. Prior choices and adaptations are frozen in design/contract.json; literature anchors are estimates/assumptions as identified above. Jobs use day,ycga without an artificial array throttle; no Scavenge.

Primary standing references follow the Aedes f0<=.05 model; older f0<=.20 results remain separate benchmarks. Effective fitting counts are2,430training+270early-stop examples/class,300/class development evaluation,and500/class newly generated final tests:15,000development+2,500final histories/group. A prespecified average of three CNN seeds uses training-only per-statistic scaling,Adam3e-4,max100epochs,validation-loss patience12 and learning-rate reduction; these are the documented northern refinement adaptations,not exact Aedes training commands. Final reports include five-class/grouped3class accuracy,precision,recall,AUC,mutation/recombination/selection/fixation-time error strata,callability strata,and empirical P(hard)+P(soft)support thresholds. Wider-coverage empirical input support is checked against newly trained reference features. Shared eligible-coordinate lists at15/25/40%are frozen before prediction for matched six-group comparisons.
'''
    coverage = ROOT / 'results/six_group_window_coverage.tsv'
    if coverage.exists():
        with coverage.open() as stream:
            rows = list(csv.DictReader(stream, delimiter='\t'))
        text += '\n### Eligible windows before classification\n\n'
        text += '| Group | Original 40% filter | New 15% filter | 25% sensitivity subset |\n|---|---:|---:|---:|\n'
        for row in rows:
            text += f"| {row['group']} | {row['eligible40']} | {row['eligible15']} | {row['eligible25']} |\n"
        text += '\nThese are eligible central 50 kb targets, not predicted sweep counts. Candidate contexts are spaced every 50 kb. Broader coverage retains upstream mapping and variant-quality masks; it relaxes the per-subwindow callable fraction, not the underlying SNP quality criteria. Simulations inherit masks from this same broader input, with physically disjoint mask-donor partitions for training and evaluation. Final simulated errors are reported by actual callability, including histories whose observation masking puts them below 15%. Undefined summaries are imputed using training-only medians rather than discarding such histories.\n'
        shared = ROOT / 'design/shared_eligible_contexts.json'
        if shared.exists():
            sets = read(shared)
            text += '\nCommon six-group eligible targets: ' + ', '.join(f"{cut}: {len(sites):,}" for cut, sites in sets.items()) + '. Use matched coordinates for between-group fractions. These panels cover callable portions of the reference and do not establish a whole-genome sweep fraction.\n'
    validation = ROOT / 'groups/north_der_node968/results/neutral_validation.json'
    if validation.exists():
        d = read(validation)
        text += '\n### Northern literature-rate neutral check\n\n'
        text += '| Summary | Observed | Simulated | Relative difference |\n|---|---:|---:|---:|\n'
        for row in d['proposed_primary']['statistics']:
            delta = row.get('relative_difference')
            label = 'not defined' if delta is None else f'{delta:+.1%}'
            text += f"| {row['statistic']} | {row['observed']:.6g} | {row['simulated']:.6g} | {label} |\n"
        text += '\nThe independent check uses 12 held-out physical backgrounds, balanced among 15–25%, 25–40%, and at least 40% callability, with two independent histories per background and rate profile. The primary pi/SFS working checks passed. LD, heterozygosity and population-structure summaries remain mismatched under the explicitly accepted pooled single-population approximation. This is not an all-statistic demographic fit. Literature-rate simulation runtimes are substantially higher than the previous LD-calibrated low-rate runs; final accuracy is pending and will be evaluated on newly generated independent histories.\n'
    text += '\n### Verified source implementations\n\n'
    text += '- [Ketchum, Matute and Schrider (2026), Aedes empirical study](https://doi.org/10.1093/molbev/msag068) and [author analysis code](https://github.com/SchriderLab/Detecting_Selection_Aedes_Aegypti_2026): 12 diploid summaries, standing-variation sweeps, variable rates and empirical mask procedure. Their empirical target was 250 kb in a 2.75 Mb context; our 50 kb target and 550 kb context remain an explicit departure. Their extraction command allows zero unmasked-fraction cutoff, followed by removal of heavily masked and zero-recombination regions. Our 15% minimum in every bin is a conservative adaptation. No empirical recombination map is available here to reproduce their zero-recombination exclusion.\n'
    text += '- [Brandvain et al. (2014), Mimulus population genomics](https://doi.org/10.1371/journal.pgen.1004410): mutation assumption of 1.5e-8 per site per generation, with a lower plant estimate discussed. This is an adopted evolutionary-rate assumption, not a direct mutation-accumulation measurement in these six groups.\n'
    text += '- [Lovell et al. (2025), Mimulus reference genomes and linkage maps](https://doi.org/10.1111/1755-0998.70012): approximately 1,260 cM across 313 Mb, or 4 cM/Mb. This anchors the exponential mean parameter, not a measured recombination rate for each focal clade. The true truncated distribution has mean 3.37125e-8, not 4e-8, and has no point mass at its upper limit.\n'
    lock = BASE / 'selection_scans/diploshic_native_groups_20261030/.current_methods.lock'
    with lock.open('a') as h:
        fcntl.flock(h, fcntl.LOCK_EX)
        for name in ['09_hard_soft_sweep_test.md', '20_current_chapter_results_summary.md', '21_progress_report_analysis_inventory.md']:
            p = BASE / name
            s = p.read_text()
            if marker in s:
                a, b = s.index(marker), s.index(end) + len(end)
                s = s[:a] + s[b:]
            p.write_text(marker + '\n' + text + end + '\n\n' + s.lstrip())
    (ROOT / 'README.md').write_text(text)


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode in ['extract', 'observations', 'fit']:
        globals()[mode](sys.argv[2], int(sys.argv[3]))
    elif mode in ['coverage_report', 'moments_inputs', 'moments_report']:
        globals()[mode](sys.argv[2])
    else:
        globals()[mode]()
