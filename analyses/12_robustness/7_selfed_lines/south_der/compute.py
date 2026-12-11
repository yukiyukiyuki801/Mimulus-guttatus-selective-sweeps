#!/usr/bin/env python3
"""Copy of the South ancestral script for another group: South ancestral diPloSHIC re-prediction without the six lab-selfed G2+ lines.

One chromosome per call. Reuses, read-only and unmodified:
  * per-chromosome genotype observations rebuilt exactly as the native pipeline
    (hardsoft_colonization_hypotheses_20261112/work/c5/<group>.<chrom>.obs.npz; parity 0.0 vs production features),
  * the production feature function vector() (922_diploshic_diversity_refinement.py: subset-level >=50%-called and
    polymorphic SNP filter, masking, 12 statistics x 11 subwindows, native normalisation -> 132 features),
  * the production 50-kb target / 550-kb context coordinates (coordinates.json),
  * the frozen own-group CNN and its training preprocessing (impute + standardise), as in
    geographic_pooling_reprediction_20261122 / diploshic_sliding50kb_step10kb_20261121 network().
Subsets: full (23), noG2plus (17), and 20 random draws of 17 from the 23 (draws fixed across chromosomes).
Usage: compute.py CHROM_INDEX(1..14)
"""
import importlib.util, json, sys, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
B = ROOT.parents[1]
GROUP = 'south_der_node1194'
INPUT = B / 'selection_scans/diploshic_literature_priors_20261030/groups' / GROUP
OBS = B / 'selection_scans/hardsoft_colonization_hypotheses_20261112/work/c5'
MODELS = B / 'selection_scans/geographic_pooling_reprediction_20261122/design/models.json'
CLASSES = ['hard', 'neutral', 'soft', 'linkedSoft', 'linkedHard']


def module(name, p):
    s = importlib.util.spec_from_file_location(name, p); m = importlib.util.module_from_spec(s)
    sys.modules[name] = m; s.loader.exec_module(m); return m


def network():
    import tensorflow as tf
    tf.config.threading.set_intra_op_parallelism_threads(1)
    tf.config.threading.set_inter_op_parallelism_threads(1)
    from keras.models import model_from_json
    info = json.loads(MODELS.read_text())[GROUP]
    d = Path(info['model_directory']); prep = json.loads((d / 'preprocessing.json').read_text())
    training = module('frozen_training', Path(info['training_source']))
    model = model_from_json((d / 'model.json').read_text()); model.load_weights(d / 'model.weights.h5')
    assert prep['class_order'] == CLASSES

    def predict(x):
        x = np.asarray(x, np.float32).reshape(-1, 12, 11, 1)
        x = training.standardize(training.impute(x, np.asarray(prep['feature_medians'])), prep['mean'], prep['std'])
        p = model.predict(x, batch_size=128, verbose=0)
        assert np.isfinite(p).all() and np.allclose(p.sum(1), 1, atol=1e-5)
        return p
    return predict, info


def subset_min_callable(pp, g, mask, idx, si):
    """Reconstructed subset callability (same rule as geographic_pooling callable_matrix):
    full-group mask minus SNPs that are <50% called or monomorphic in the subset; min over 11 subwindows."""
    nbins = len(mask) // 50000
    exposure = mask[:nbins * 50000].reshape(nbins, 50000).sum(1)
    gt = g[:, idx]; valid = ((gt >= 0) & (gt <= 1)).all(2); n = 2 * valid.sum(1)
    ac = np.where(valid[:, :, None], gt, 0).sum((1, 2))
    bad = (valid.mean(1) < .5) | (ac == 0) | (ac == n)
    pos = pp[bad & mask[pp]]
    counts = exposure - np.bincount(pos // 50000, minlength=nbins + 1)[:nbins]
    return np.min(counts[si[:, None] + np.arange(11)], axis=1) / 50000


_STATE = None


def _target(j):
    feature, pp, g, mask, coords, idxs = _STATE
    a = int(coords[j]['context_start0']); b = a + 550000
    left, right = np.searchsorted(pp, [a, b])
    lp = pp[left:right] - a; lg = g[left:right]; lm = mask[a:b]
    return np.stack([feature.vector(lp, lg[:, idx], lm) for idx in idxs])


def main(task):
    t0 = time.time()
    design = json.loads((ROOT / 'design/subsets.json').read_text())
    chrom = f'Chr_{task:02d}'
    names = json.loads((INPUT / 'design/group_profile.json').read_text())['sample_names']
    assert names == design['sample_order']
    subsets = {k: np.asarray(v, int) for k, v in design['subsets'].items()}
    z = np.load(OBS / f'{GROUP}.{chrom}.obs.npz')
    length = int(z['length']); pp = z['positions']; g = z['genotypes']
    mask = np.unpackbits(z['mask_packed'])[:length].astype(bool)
    assert list(z['sample_names']) == names
    coords = json.loads((INPUT / 'features' / chrom / 'coordinates.json').read_text())
    info_models = json.loads(MODELS.read_text())[GROUP]
    feature = module('frozen_features', Path(info_models['feature_source']))
    keys = list(subsets)
    global _STATE
    _STATE = (feature, pp, g, mask, coords, [subsets[k] for k in keys])
    import multiprocessing as mp, os
    with mp.get_context('fork').Pool(int(os.environ.get('SLURM_CPUS_PER_TASK', '1'))) as pool:
        X = np.stack(pool.map(_target, range(len(coords)), chunksize=1), axis=1)
    si = np.array([int(c['subwindow_index']) for c in coords])
    mincall = np.array([subset_min_callable(pp, g, mask, subsets[k], si) for k in keys])
    with np.load(INPUT / 'features' / chrom / 'features.npz') as f:
        prod_x = f['features']
    feat_delta = float(np.nanmax(np.abs(X[keys.index('full')] - prod_x)))
    same_nan = bool((np.isnan(X[keys.index('full')]) == np.isnan(prod_x)).all())
    predict, _ = network()
    P = predict(X.reshape(-1, 132)).reshape(len(keys), len(coords), 5)
    out = ROOT / 'runs' / chrom; out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out / 'predictions.npz', keys=np.array(keys), probability=P, features=X,
                        target_start0=np.array([int(c['target_start0']) for c in coords]),
                        min_callable=mincall, production_min_callable=np.array([float(c['min_callable_fraction']) for c in coords]))
    done = dict(chrom=chrom, targets=len(coords), subsets=len(keys), full_feature_max_abs_diff_vs_production=feat_delta,
                full_feature_nan_pattern_identical=same_nan, seconds=time.time() - t0)
    (out / 'completion.json').write_text(json.dumps(done, indent=2) + '\n')
    print(done)


if __name__ == '__main__':
    main(int(sys.argv[1]))
