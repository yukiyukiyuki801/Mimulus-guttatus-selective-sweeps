#!/usr/bin/env python3
"""C4b: features (training-identical observation via c4b_common.observe) and frozen diPloSHIC calls for
simulated replicates. Usage: c4b_features_classify.py <model_dir A|B|C> <file glob>. Run with diploshic_env.
For each replicate: der_pooled (der classifier), anc_core (anc classifier), der_local and 5 der_random draws (der classifier)."""
import glob, json, os, sys, numpy as np, pandas as pd
os.environ.setdefault('TF_CPP_MIN_LOG_LEVEL', '2')
sys.path.insert(0, '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/software')
import c4b_common as C
from keras.models import model_from_json
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; ACTIVE = json.load(open(f'{SS}/diploshic_active_group_results_20261110.json'))['groups']
CL = np.array(['hard', 'neutral', 'soft', 'linkedSoft', 'linkedHard'])
W = f'{SS}/hardsoft_colonization_hypotheses_20261112/work/c4b'
sub, pattern = sys.argv[1], sys.argv[2]
_m = {}
def model(g):
    if g not in _m:
        d = f"{ACTIVE[g]['root']}/models/old_recipe_01"; prep = json.load(open(f'{d}/preprocessing.json'))
        m = model_from_json(open(f'{d}/model.json').read()); m.load_weights(f'{d}/model.weights.h5'); _m[g] = (m, prep)
    return _m[g]
rows = []
for fn in sorted(glob.glob(f'{W}/{sub}/{pattern}')):
    z = np.load(fn); P = json.loads(str(z['params'])); G = z['G']; pos = z['pos']
    if P.get('status', 'ok') != 'ok': rows.append(dict(file=os.path.basename(fn), **{k: v for k, v in P.items() if not isinstance(v, (dict, list))})); continue
    rng = np.random.default_rng(P['seed'] + 99)
    ind = {int(k): v for k, v in P['ind_index'].items()}
    for name, (grp, ids) in C.sample_sets(P['region'], rng, ind).items():
        cols = np.array([[2 * i, 2 * i + 1] for i in ids]).ravel()
        x = C.observe(grp, pos, G[:, cols], rng)
        m, prep = model(grp); med = np.asarray(prep['feature_medians'], np.float32)
        xx = ((np.where(np.isfinite(x), x, med) - prep['mean']) / prep['std']).reshape(1, 12, 11, 1)
        p = m.predict(xx, verbose=0)[0]
        rows.append(dict(file=os.path.basename(fn), sample=name, classifier=grp, call=CL[p.argmax()], win=float(p.max()),
                         **{f'p_{c}': float(v) for c, v in zip(CL, p)}, **{k: v for k, v in P.items() if not isinstance(v, (dict, list))}))
out = f"{W}/calls_{sub}_{pattern.replace('*', 'X').replace('.npz', '')}.tsv"
pd.DataFrame(rows).to_csv(out, sep='\t', index=False); print(out, len(rows))
