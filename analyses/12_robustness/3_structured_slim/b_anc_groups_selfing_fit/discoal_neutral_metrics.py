"""the same diversity statistics as the structured-SLiM fit, computed on the diPloSHIC training model.
Replays recorded diPloSHIC NEUTRAL discoal histories (model_selection role; recorded mu, r, seed and mask donor; each group's own
one-population moments history and 873 simulator command, as in H0), builds diploids from consecutive haplotype pairs (the
diPloSHIC convention), applies the donor's callable mask and per-sample missing-genotype pattern exactly as the structured-SLiM
`simulated()` observation, then calls this pipeline's `full_metrics()` (pi, heterozygosity, Fis, LD 0-5 / 5-20 kb, G12, pair
identity, rare fraction, FST among the real sampling localities using the group's chosen structured config). Discoal has no
localities or selfing, so locality FST and Fis are expected near 0: this is what the training model implies.
Usage: python discoal_neutral_metrics.py <group> <task>   (5 replicates per task). Output: results/discoal_neutral/<group>/rep_*.json"""
import sys, json, glob, os, importlib.util
from pathlib import Path
import numpy as np
R = Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/neutral_structure_selfing_fit_20261118')
sys.path.insert(0, str(R / 'software'))
from metrics import full_metrics
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
ACT = json.load(open(f'{SS}/diploshic_active_group_results_20261110.json'))['groups']
g, task = sys.argv[1], int(sys.argv[2]); per = int(sys.argv[3]) if len(sys.argv) > 3 else 5  # per=1: one replicate per task (parallel)
chosen = {l.split('\t')[0]: l.split('\t')[1] for l in open(R / 'continuation_20261119/results/chosen_backgrounds.tsv').read().splitlines()[1:]}
cfg = json.load(open(R / 'design/configs.json'))[chosen[g]]
root = ACT[g]['root']
spec = importlib.util.spec_from_file_location('sim873', f'{root}/software/873_diploshic_improvement_simulations.py')
sim = importlib.util.module_from_spec(spec); spec.loader.exec_module(sim)
con = json.load(open(f'{root}/design/contract.json')); h = con['background']['history']; n = con['sample_diploids']
assert n == sum(len(a['sample_indices']) for a in cfg['sampling']), (n, 'sample size differs from structured config')
donors = {d['task_id']: d for d in json.load(open(f'{root}/design/mask_donors.json'))}
reps = []
for f in sorted(glob.glob(f'{root}/runs/case_*/completion.json')):
    for r in json.load(open(f)).get('rows', []):
        if r.get('state') == 'complete' and r['mechanism'] == 'neutral' and r['role'] == 'model_selection': reps.append(r)
reps = sorted(reps, key=lambda r: r['replicate'])[(task - 1) * per: task * per]
out = R / 'results/discoal_neutral' / g; out.mkdir(parents=True, exist_ok=True)
tmp = Path(os.environ.get('TMPDIR', '/tmp')) / f'discoal_{g}_{task}_{os.getpid()}'; tmp.mkdir(parents=True, exist_ok=True)
for r in reps:
    dest = out / f"rep_{r['replicate']:05d}.json"
    if dest.exists(): continue
    stem = tmp / f"rep_{r['replicate']:05d}"
    cmd = sim.command(h, n, 550000, r['mu'], r['r'], 0., 0, r['selected_position_fraction'], 0., 0, trajectory_N=h['reference_diploid_Ne'])
    res = sim.execute(cmd, stem, r['seed'], 21600); assert res['state'] == 'complete', res
    pp, hh = sim.parse_ms(stem.with_suffix('.ms'), n)
    dn = donors[r['mask_bank_id']]
    with np.load(dn['path']) as z:
        mask = np.unpackbits(z['callable_mask_packed'])[:550000].astype(bool); eg = z['genotypes']
    gt = hh.reshape(-1, n, 2).astype(np.int8).copy()
    gt[(eg[np.arange(len(gt)) % len(eg)] < 0).any(2)] = -1
    v = full_metrics(pp.astype(int), gt, mask, r['seed'], cfg)
    v.update(replicate=r['replicate'], seed=r['seed'], mu=r['mu'], r=r['r'], mask_bank_id=r['mask_bank_id'], model='discoal_diPloSHIC_training')
    dest.write_text(json.dumps(v, indent=1))
    for ext in ('.ms', '.stderr'):
        try: os.remove(f'{stem}{ext}')
        except FileNotFoundError: pass
print('done', g, task)
