#!/usr/bin/env python3
"""C4b shared code: observe simulated haplotypes exactly like the frozen diPloSHIC training simulations
(942_diploshic_literature_selection.py): keep simulated sites inside a random empirical 550-kb donor's callable mask, copy the
donor's per-sample missing-genotype pattern (site i <- donor site i mod n), then the 941 feature function (vector).
Sampling design (mirrors the empirical local test):
  North: derived pooled 28 = far demes K (12), K-1 (12), K-2 (4); ancestral 18 from the core deme;
         local = deme K alone (12); random12 = 5 random 12-diploid draws from the pooled 28.
  South: derived pooled 22 = demes 3 (8), 2 (8), 1 (6); ancestral 23 from the core; local = deme 3 alone (8); random8 = 5 draws.
  Coast (added 14 Nov 2026): derived pooled 17 = demes 3 (6), 2 (6), 1 (5); ancestral 23; local = deme 3 (6); random6 = 5 draws.
  Mask donors are read from each group's ACTIVE production root (identical paths for five groups; coast_anc uses its refit root).
Each sample uses a donor from its own group's training mask-donor list (seeded); subsets use the donor's first n columns."""
import importlib.util, json, numpy as np
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
SRC = f'{SS}/diploshic_literature_priors_20261030/groups'; ACT = f'{SS}/diploshic_single_cnn_s001_20261101/groups'
_f = {}
def feat(group):
    if group not in _f:
        spec = importlib.util.spec_from_file_location(f'lf_{group}', f'{SRC}/{group}/software/941_diploshic_literature_features.py')
        m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); _f[group] = m
    return _f[group]
_d = {}
ACTIVE = json.load(open(f'{SS}/diploshic_active_group_results_20261110.json'))['groups']
def donors(group):
    if group not in _d: _d[group] = json.load(open(f"{ACTIVE[group]['root']}/design/mask_donors.json"))
    return _d[group]
DESIGN = {'north': dict(der='north_der_node968', anc='north_anc_node672', far=[12, 12, 4], anc_n=18, local_n=12),
          'south': dict(der='south_der_node1194', anc='south_anc_node1145_noSCH', far=[8, 8, 6], anc_n=23, local_n=8),
          'coast': dict(der='coast_der_node1057', anc='coast_anc_node997', far=[6, 6, 5], anc_n=23, local_n=6)}
def observe(group, pos, hap, rng, ncols=None):
    """pos: 0-based int positions (sites); hap: sites x (2n) 0/1 haplotypes (diploid i = columns 2i, 2i+1)."""
    d = donors(group)[int(rng.integers(len(donors(group))))]
    with np.load(d['path']) as z:
        eg = z['genotypes']; mask = np.unpackbits(z['callable_mask_packed'])[:550000].astype(bool)
    n = hap.shape[1] // 2; eg = eg[:, :n, :] if ncols is None else eg[:, :ncols, :]
    assert eg.shape[1] == n, (eg.shape, n)
    pos = np.asarray(pos, np.int64); ok = (pos >= 0) & (pos < 550000); pos, hap = pos[ok], hap[ok]
    order = np.argsort(pos, kind='stable'); pos, hap = pos[order], hap[order]
    u = np.r_[True, np.diff(pos) > 0]; pos, hap = pos[u], hap[u]
    keep = mask[pos]; pp, h = pos[keep].astype(np.int32), hap[keep]
    g = h.reshape(len(h), n, 2).astype(np.int8)
    if len(g): g[(eg[np.arange(len(g)) % len(eg)] < 0).any(2)] = -1
    f = feat(group); pp, g, m = f.filter_observations(pp, g, mask)
    return f.normalize(f.raw_subwindows(pp, g, m)).astype(np.float32)
def sample_sets(region, rng, ind_index):
    """ind_index: dict deme -> list of diploid indices (in the tree sequence) ; returns dict name -> (group, list of diploid ids)."""
    D = DESIGN[region]; K = max(k for k in ind_index if k != 0); out = {}
    far = []
    for j, n in enumerate(D['far']): far += list(ind_index[K - j][:n])
    out['der_pooled'] = (D['der'], far); out['anc_core'] = (D['anc'], list(ind_index[0][:D['anc_n']]))
    out['der_local'] = (D['der'], far[:D['local_n']])
    for r in range(5): out[f'der_random{D["local_n"]}_{r}'] = (D['der'], list(rng.choice(far, D['local_n'], replace=False)))
    return out
