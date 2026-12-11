"""sample-size test (C5) under the CURRENT rules. Reuses the saved C5 features
(hardsoft_colonization_hypotheses_20261112/work/c5: full group and 5 random downsamples of the larger group of each pair to the
smaller partner's n (5 saved replicates); features from the exact feature functions, parity verified) and the frozen CNNs of both groups of the pair.
Windows: H6 keep_primary of the larger group. Calls: P(H)+P(S) >= 0.9, 3-fold rule. Hard share = hard / (hard + soft)."""
import json, os, numpy as np, pandas as pd
os.environ.setdefault('TF_CPP_MIN_LOG_LEVEL', '2')
from keras.models import model_from_json
from keras import backend as K
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
W = f'{SS}/hardsoft_colonization_hypotheses_20261112/work/c5'; O = f'{SS}/robustness_current_rules_20261205'
SRC = f'{SS}/diploshic_literature_priors_20261030/groups'
ACTIVE = json.load(open(f'{SS}/diploshic_active_group_results_20261110.json'))['groups']
PLAN = [('north_der_node968', 'north_anc_node672', 18), ('coast_anc_node997', 'coast_der_node1057', 17), ('south_anc_node1145_noSCH', 'south_der_node1194', 22)]
H = pd.read_csv(f'{SS}/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv', sep='\t')
keepset = {(g, c, int(s)) for g, c, s, k in zip(H.group, H.chrom, H.start0, H.keep_primary.astype(str)) if k == 'True'}
def predict(gm, x):
    d = f"{ACTIVE[gm]['root']}/models/old_recipe_01"; prep = json.load(open(f'{d}/preprocessing.json'))
    med = np.asarray(prep['feature_medians'], np.float32)
    xx = ((np.where(np.isfinite(x), x, med[None, :]) - prep['mean']) / prep['std']).reshape(-1, 12, 11, 1)
    m = model_from_json(open(f'{d}/model.json').read()); m.load_weights(f'{d}/model.weights.h5'); p = m.predict(xx, verbose=0); K.clear_session(); return p
def tally(p):   # class order hard, neutral, soft, linkedSoft, linkedHard
    sw = p[:, 0] + p[:, 2] >= .9; h = sw & (p[:, 0] >= 3 * p[:, 2]); s = sw & (p[:, 2] >= 3 * p[:, 0])
    return int(h.sum()), int(s.sum()), int((sw & ~h & ~s).sum())
rows = []
for big, small, n in PLAN:
    full, reps, coords = [], [], []
    for t in json.load(open(f'{SRC}/{big}/design/chromosomes.json')):
        z = np.load(f"{W}/{big}.{t['chrom']}.c5_features.npz", allow_pickle=True); full.append(z['full']); reps.append(z['reps']); coords += [tuple(c) for c in z['coords']]
    full = np.concatenate(full); reps = np.concatenate(reps, axis=1); keep = np.array([(big, c, int(s)) in keepset for c, s in coords])
    for clf in (big, small):
        for r, x in [(-1, full)] + list(enumerate(reps)):
            h, s, a = tally(predict(clf, x[keep]))
            rows.append(dict(group=big, partner=small, classifier=clf, classifier_role='own' if clf == big else 'partner (trained at matched n)', sample='full' if r < 0 else 'downsampled',
                             n_diploids='all' if r < 0 else n, rep=r, windows=int(keep.sum()), hard=h, soft=s, ambiguous=a, hard_share=h / (h + s) if h + s else np.nan))
D = pd.DataFrame(rows); D.to_csv(f'{O}/results/c5_sample_size_current_rules.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print(D.groupby(['group', 'classifier', 'sample']).agg(hard_share=('hard_share', 'mean'), lo=('hard_share', 'min'), hi=('hard_share', 'max'), hard=('hard', 'mean'), soft=('soft', 'mean')).round(3))
