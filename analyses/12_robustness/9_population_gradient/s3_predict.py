#!/usr/bin/env python3
"""step 3: frozen diPloSHIC predictions for every unit/control set with BOTH classifiers of its three-clade
(ancestral and derived models; same preprocessing as the frozen pipeline), each on its own eligible target windows. Writes one row per
set x classifier x window with the five class probabilities, call and winning score, plus raw G12 and G2/G1. Run with diploshic_env."""
import glob, json, os, sys
os.environ.setdefault('TF_CPP_MIN_LOG_LEVEL', '2')
import numpy as np, pandas as pd
from keras.models import model_from_json
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208'
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
SRC = f'{SS}/diploshic_literature_priors_20261030/groups'
ACTIVE = json.load(open(f'{SS}/diploshic_active_group_results_20261110.json'))['groups']
CL = {'northern': ['north_anc_node672', 'north_der_node968'], 'coastal': ['coast_anc_node997', 'coast_der_node1057'],
      'southern': ['south_anc_node1145_noSCH', 'south_der_node1194']}
CLASSES = np.array(['hard', 'neutral', 'soft', 'linkedSoft', 'linkedHard'])
sets = {s['set_id']: s for s in json.load(open(f'{R}/design/unit_sets.json'))}
models, elig = {}, {}
for gs in CL.values():
    for g in gs:
        d = f"{ACTIVE[g]['root']}/models/old_recipe_01"; prep = json.load(open(f'{d}/preprocessing.json'))
        m = model_from_json(open(f'{d}/model.json').read()); m.load_weights(f'{d}/model.weights.h5'); models[g] = (m, prep)
        elig[g] = {(c['chrom'], c['target_start0']) for ch in range(1, 15)
                   for c in json.load(open(f'{SRC}/{g}/features/Chr_{ch:02d}/coordinates.json'))}
chrom = sys.argv[1]; rows = []
for fn in sorted(glob.glob(f'{R}/work/feat/{chrom}.c*.npz')):
    z = np.load(fn)
    for key in [k for k in z.files if k.endswith('__X')]:
        sid = key[:-3]; s = sets[sid]; X = z[key]; H = z[sid + '__H']; T = z[sid + '__T']
        for g in CL[s['clade3']]:
            keep = np.array([(chrom, int(t)) in elig[g] for t in T])
            if not keep.any(): continue
            m, prep = models[g]; med = np.asarray(prep['feature_medians'], np.float32); x = X[keep]
            xx = ((np.where(np.isfinite(x), x, med) - prep['mean']) / prep['std']).reshape(-1, 12, 11, 1)
            p = m.predict(xx, verbose=0, batch_size=512)
            for t, pr, h in zip(T[keep], p, H[keep]):
                rows.append(dict(set_id=sid, design=s['design'], kind=s['kind'], unit=s['unit'], clade3=s['clade3'], lineage=s['lineage'],
                                 classifier=g, chrom=chrom, target_start0=int(t), call=CLASSES[pr.argmax()], win=float(pr.max()),
                                 **{f'p_{c}': float(v) for c, v in zip(CLASSES, pr)}, G12=float(h[0]), G2G1=float(h[1])))
pd.DataFrame(rows).to_csv(f'{R}/work/pred_{chrom}.tsv.gz', sep='\t', index=False); print(chrom, len(rows))
