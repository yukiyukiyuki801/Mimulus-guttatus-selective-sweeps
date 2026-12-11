#!/usr/bin/env python3
"""H13 (24 Nov 2026; rerun of C4a with the current rules: detection P(hard)+P(soft) >= 0.9, 3-fold typing; all five classes): classify every group's held-out simulated windows (neutral, hard, soft = standing05;
300 each, simulated under that group's own fitted one-population history) with all six frozen CNNs.
Asks (i) does neutral demography alone yield sweep calls and are they soft-leaning in derived histories, and
(ii) does a derived history make true hard sweeps look soft under a common classifier."""
import json, os
import numpy as np, pandas as pd
os.environ.setdefault('TF_CPP_MIN_LOG_LEVEL', '2')
from keras.models import model_from_json
from keras import backend as K
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; OUT = f'{SS}/hardsoft_colonization_hypotheses_20261112/results'
ACTIVE = json.load(open(f'{SS}/diploshic_active_group_results_20261110.json'))['groups']
G = ['coast_anc_node997', 'coast_der_node1057', 'north_anc_node672', 'north_der_node968', 'south_anc_node1145_noSCH', 'south_der_node1194']
CL = np.array(['hard', 'neutral', 'soft', 'linkedSoft', 'linkedHard'])
models = {}
for gm in G:
    d = f"{ACTIVE[gm]['root']}/models/old_recipe_01"; prep = json.load(open(f'{d}/preprocessing.json'))
    m = model_from_json(open(f'{d}/model.json').read()); m.load_weights(f'{d}/model.weights.h5'); models[gm] = (m, prep)
rows = []
for gs in G:
    for sim in ('neutral', 'hard', 'standing05', 'linkedHard', 'linkedStanding05'):
        x = np.load(f"{ACTIVE[gs]['root']}/libraries/model_selection/{sim}.npz")['features'].astype(np.float32)
        for gm in G:
            m, prep = models[gm]; med = np.asarray(prep['feature_medians'], np.float32)
            xx = ((np.where(np.isfinite(x), x, med[None, :]) - prep['mean']) / prep['std']).reshape(-1, 12, 11, 1)
            p = m.predict(xx, verbose=0); ph, ps = p[:, 0], p[:, 2]; det = (ph + ps) >= 0.9
            typ = np.where(~det, 'not_detected', np.where(ph >= 3 * ps, 'hard', np.where(ps >= 3 * ph, 'soft', 'ambiguous')))
            h, s = (typ == 'hard').sum(), (typ == 'soft').sum(); n = len(typ)
            rows.append(dict(sims_of=gs, true_class=sim, classifier_of=gm, own=gs == gm, n=n, detected=det.mean(), typed_hard=h / n, typed_soft=s / n,
                             ambiguous=(typ == 'ambiguous').mean(), hard_share=h / (h + s) if h + s else np.nan))
D = pd.DataFrame(rows); D.to_csv(f'{OUT}/H13_crossdemography_current_rule.tsv', sep='\t', index=False)
json.dump(dict(status='complete', analysis='', test='H13'), open(f'{OUT}/H13_completion.json', 'w'))
s = lambda g: g.split('_node')[0]
D['s'] = D.sims_of.map(s); D['c'] = D.classifier_of.map(s)
pd.set_option('display.width', 220)
for tc, v in (('neutral', 'detected'), ('hard', 'typed_hard'), ('hard', 'typed_soft'), ('standing05', 'typed_soft'), ('standing05', 'typed_hard'), ('hard', 'detected'), ('standing05', 'detected')):
    print(tc, v); print(D[D.true_class == tc].pivot(index='s', columns='c', values=v).round(2))
