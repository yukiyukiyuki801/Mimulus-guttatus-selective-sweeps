#!/usr/bin/env python3
"""H14 (24 Nov 2026): rerun of C3 (classifier swap on REAL windows) with the current reporting rules:
SNP-poor targets removed (H6 keep_primary: >= 200 SNPs, >= 30% callable, in the FEATURES group), detection P(hard)+P(soft) >= 0.9
(0.7 also), 3-fold typing. Change ratio = count under classifier X / count under the group's own classifier.
Each group's empirical feature windows (132 features) are classified by every group's frozen CNN, using that
classifier's own preprocessing (median imputation, then scalar standardization), reproducing old_predict in
947_diploshic_cnn_recipe_comparison.py. Parity check: own-model probabilities must match the frozen
empirical probabilities. If hard share follows the feature windows (rows) the contrast is in the data; if it
follows the classifier (columns) it is a training-history effect."""
import json, os
import numpy as np, pandas as pd
os.environ.setdefault('TF_CPP_MIN_LOG_LEVEL', '2')
from keras.models import model_from_json
from keras import backend as K

SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
OUT = f'{SS}/hardsoft_colonization_hypotheses_20261112/results'
SRC = f'{SS}/diploshic_literature_priors_20261030/groups'
ACTIVE = json.load(open(f'{SS}/diploshic_active_group_results_20261110.json'))['groups']
G = ['coast_anc_node997', 'coast_der_node1057', 'north_anc_node672', 'north_der_node968', 'south_anc_node1145_noSCH', 'south_der_node1194']
CL = ['hard', 'neutral', 'soft', 'linkedSoft', 'linkedHard']   # class order of the frozen probability columns (checked by parity)


def features(g):
    xs, coords = [], []
    for t in json.load(open(f'{SRC}/{g}/design/chromosomes.json')):
        with np.load(f"{SRC}/{g}/features/{t['chrom']}/features.npz") as z: xs.append(z['features'])
        coords += [(c['chrom'], c['target_start0']) for c in json.load(open(f"{SRC}/{g}/features/{t['chrom']}/coordinates.json"))]
    return np.concatenate(xs).astype(np.float32), coords


def predict(gm, x):
    d = f"{ACTIVE[gm]['root']}/models/old_recipe_01"
    prep = json.load(open(f'{d}/preprocessing.json'))
    med = np.asarray(prep['feature_medians'], np.float32)
    xx = np.where(np.isfinite(x), x, med[None, :])
    xx = ((xx - prep['mean']) / prep['std']).reshape(-1, 12, 11, 1)
    m = model_from_json(open(f'{d}/model.json').read()); m.load_weights(f'{d}/model.weights.h5')
    p = m.predict(xx, verbose=0); K.clear_session(); return p


K6 = pd.read_csv(f'{OUT}/H6_targets_with_SNP_counts.tsv', sep='\t')
keepset = {g: set(map(tuple, x[x.keep_primary][['chrom', 'start0']].values)) for g, x in K6.groupby('group')}
rows, parity = [], {}
for gf in G:
    x, coords = features(gf)
    keep = np.array([c in keepset[gf] for c in coords])
    frozen = np.load(f"{ACTIVE[gf]['root']}/results/frozen_empirical_probabilities.npz")['probability']
    for gm in G:
        p = predict(gm, x)
        if gm == gf: parity[gf] = dict(max_abs_diff=float(np.abs(p - frozen).max()), n=int(len(p)))
        pk = p[keep]; ph, ps = pk[:, 0], pk[:, 2]
        for cut in (0.9, 0.7):
            det = (ph + ps) >= cut
            typ = np.where(~det, 'none', np.where(ph >= 3 * ps, 'hard', np.where(ps >= 3 * ph, 'soft', 'ambiguous')))
            nh, ns, na = int((typ == 'hard').sum()), int((typ == 'soft').sum()), int((typ == 'ambiguous').sum())
            rows.append(dict(features_of=gf, classifier_of=gm, own=gf == gm, cutoff=cut, n_windows=int(keep.sum()), detected=int(det.sum()),
                             n_hard=nh, n_soft=ns, n_ambiguous=na, hard_share=nh / (nh + ns) if nh + ns else np.nan))
R = pd.DataFrame(rows)
own = R[R.own].set_index(['features_of', 'cutoff'])
for c in ['detected', 'n_hard', 'n_soft']:
    R[c + '_ratio_vs_own'] = R.apply(lambda r: r[c] / own.loc[(r.features_of, r.cutoff), c] if own.loc[(r.features_of, r.cutoff), c] else np.nan, axis=1)
R.to_csv(f'{OUT}/H14_classifier_swap_current_rule.tsv', sep='\t', index=False)
json.dump(dict(status='complete', test='H14', parity_own_model_vs_frozen=parity), open(f'{OUT}/H14_completion.json', 'w'), indent=1)
pd.set_option('display.width', 220)
print(json.dumps(parity, indent=1))
r = R[R.cutoff == 0.9]
for v in ['hard_share', 'n_hard', 'n_soft', 'detected']: print(v); print(r.pivot(index='features_of', columns='classifier_of', values=v).round(2))
