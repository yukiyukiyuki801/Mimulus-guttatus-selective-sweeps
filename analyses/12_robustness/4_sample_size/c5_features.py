#!/usr/bin/env python3
"""C5 step 2: features for the full sample (parity with features.npz) and for
N_REP random subsamples of `n_keep` diploids, at the own window coordinates, using 
941_diploshic_literature_features.py functions (filter_observations, raw_subwindows, normalize). Run with diploshic_env."""
import importlib.util, json, sys
from pathlib import Path
import numpy as np
SRC = Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/diploshic_literature_priors_20261030/groups')
group, task_id, n_keep, work = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), Path(sys.argv[4])
N_REP = 5
spec = importlib.util.spec_from_file_location('lf', SRC / group / 'software/941_diploshic_literature_features.py')
f = importlib.util.module_from_spec(spec); spec.loader.exec_module(f)
chrom = json.load(open(SRC / group / 'design/chromosomes.json'))[task_id - 1]['chrom']
coords = json.load(open(SRC / group / 'features' / chrom / 'coordinates.json'))
stored = np.load(SRC / group / 'features' / chrom / 'features.npz')['features']
z = np.load(work / f'{group}.{chrom}.obs.npz'); L = int(z['length'])
pp0, g0, mask0 = z['positions'], z['genotypes'], np.unpackbits(z['mask_packed'])[:L].astype(bool)


def feats(g):
    pp, gg, mask = f.filter_observations(pp0, g, mask0)
    raw = f.raw_subwindows(pp, gg, mask)
    return np.asarray([f.normalize(raw[:, c['subwindow_index']:c['subwindow_index'] + 11]) for c in coords], np.float32).reshape(-1, 132)


full = feats(g0)
fin = np.isfinite(full) & np.isfinite(stored)
parity = dict(group=group, chrom=chrom, n_windows=len(coords), same_finite_pattern=bool(np.array_equal(np.isfinite(full), np.isfinite(stored))),
              max_abs_diff=float(np.abs(full[fin] - stored[fin]).max()) if fin.any() else 0.0)
reps = []
for r in range(N_REP):
    rng = np.random.default_rng(int(20261112 + 1000 * task_id + r))
    idx = np.sort(rng.choice(g0.shape[1], n_keep, replace=False))
    reps.append(feats(g0[:, idx]))
np.savez_compressed(work / f'{group}.{chrom}.c5_features.npz', full=full, reps=np.stack(reps),
                    coords=np.asarray([(c['chrom'], c['target_start0']) for c in coords], dtype=object))
json.dump(parity, open(work / f'{group}.{chrom}.parity.json', 'w'))
print(json.dumps(parity))
