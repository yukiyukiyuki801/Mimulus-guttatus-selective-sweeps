#!/usr/bin/env python3
"""step 2: diPloSHIC features for population units of equal sample size, using the frozen 941 feature
code on the 662-genome observations (step 1). Units = the 55 GEA populations (sets from s0_unit_sets.py). Features are computed on the union of
the target windows of the clade's ancestral and derived classifiers. Raw central-subwindow diplo_H12 and diplo_H2/H1 (multilocus-genotype
G12 and G2/G1, part of the diPloSHIC feature set) are also saved. Args: chromosome chunk nchunk. Run with diploshic_env."""
import importlib.util, json, sys
import numpy as np, pandas as pd
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208'
# genotype observations (step 1) are reused read-only from the original analysis (same 662 genomes, same site rules)
OBS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_existing_classifiers_20261114/work/obs'
# optional 4th/5th args (parity check): alternative set file and output path
OBS_SETS = sys.argv[4] if len(sys.argv) > 4 else None
SRC = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/diploshic_literature_priors_20261030/groups'
CL = {'northern': ['north_anc_node672', 'north_der_node968'], 'coastal': ['coast_anc_node997', 'coast_der_node1057'],
      'southern': ['south_anc_node1145_noSCH', 'south_der_node1194']}
chrom, chunk, nchunk = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
spec = importlib.util.spec_from_file_location('lf', f'{SRC}/north_der_node968/software/941_diploshic_literature_features.py')
f = importlib.util.module_from_spec(spec); spec.loader.exec_module(f)
meta = pd.read_csv(f'{R}/design/sample_metadata_662.tsv', sep='\t')
z = np.load(f'{OBS}/{chrom}.obs662.npz'); names = list(z['sample_names']); L = int(z['length'])
pos0, g0, mask0 = z['positions'], z['genotypes'], np.unpackbits(z['mask_packed'])[:L].astype(bool)
col = {s: i for i, s in enumerate(names)}
# unit sets are built by s0_unit_sets.py (55 GEA populations); same draw scheme/seed as the original
sets = [(x['set_id'], x['design'], x['kind'], x['unit'], x['clade3'], x['lineage'], [col[y] for y in x['samples']])
        for x in json.load(open(OBS_SETS if len(sys.argv) > 4 else f'{R}/design/unit_sets.json'))]
coords = {}
for c3, gs in CL.items():
    cc = {}
    for g in gs:
        for c in json.load(open(f'{SRC}/{g}/features/{chrom}/coordinates.json')): cc[c['subwindow_index']] = c['target_start0']
    coords[c3] = sorted(cc.items())
out = {}
for k, (sid, design, kind, u, c3, lin, idx) in enumerate(sets):
    if k % nchunk != chunk: continue
    pp, gg, mask = f.filter_observations(pos0, g0[:, idx], mask0)
    raw = f.raw_subwindows(pp, gg, mask)
    X = np.asarray([f.normalize(raw[:, si:si + 11]) for si, _ in coords[c3]], np.float32)
    H = np.asarray([[raw[8, si + 5], raw[9, si + 5]] for si, _ in coords[c3]], np.float32)
    out[sid] = (X, H, np.asarray([t for _, t in coords[c3]], np.int64))
np.savez_compressed(sys.argv[5] if len(sys.argv) > 5 else f'{R}/work/feat/{chrom}.c{chunk:02d}.npz', **{f'{s}__X': v[0] for s, v in out.items()},
                    **{f'{s}__H': v[1] for s, v in out.items()}, **{f'{s}__T': v[2] for s, v in out.items()})
print(chrom, chunk, len(out), 'sets')
