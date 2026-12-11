"""Shared observation, feature and rate definitions for the literature branch."""
import numpy as np

STATS = ['pi', 'thetaW', 'tajD', 'distVar', 'distSkew', 'distKurt', 'nDiplos',
         'diplo_H1', 'diplo_H12', 'diplo_H2/H1', 'diplo_ZnS', 'diplo_Omega']
SUBWINDOW = 50000


def filter_observations(pp, g, mask):
    """Use the same post-missingness SNP rule in VCF and simulated observations."""
    pp, g, mask = np.asarray(pp, np.int32), np.asarray(g, np.int8), mask.copy()
    if not len(pp):
        return pp, g, mask
    valid = ((g >= 0) & (g <= 1)).all(2)
    n = 2 * valid.sum(1)
    k = np.where(valid[:, :, None], g, 0).sum((1, 2))
    ok = (valid.mean(1) >= .5) & (k > 0) & (k < n)
    mask[pp[~ok]] = False
    keep = ok & mask[pp]
    return pp[keep], g[keep], mask


def raw_subwindows(pp, g, mask):
    import allel
    import diploshic.fvTools as fv
    n_bins = len(mask) // SUBWINDOW
    sv = {n: [[]] for n in STATS}
    if len(pp):
        ga = allel.GenotypeArray(g)
        ac = np.asarray(ga.count_alleles())
        pos = allel.SortedIndex(pp + 1)
    for j in range(n_bins):
        a, b = j * SUBWINDOW + 1, (j + 1) * SUBWINDOW
        left, right = np.searchsorted(pp, [a - 1, b])
        if right > left:
            sub = ga.subset(sel0=np.arange(left, right))
            dosage = sub.to_n_alt()
            for name in STATS:
                if name == 'diplo_ZnS':
                    matrix = fv.fast_r2_matrix_diploid(dosage)
                    n = len(matrix)
                    sv[name][0].append(float(matrix.sum() / (n * (n - 1))) if n > 1 else 0.)
                    sv['diplo_Omega'][0].append(float(fv.numba_omega(matrix)) if n > 1 else 0.)
                else:
                    fv.calcAndAppendStatValDiplo(ac, pos, name, a, b, sv, 0, j, sub, mask, genosNAlt=dosage)
        else:
            for name in STATS:
                fv.appendStatValsForMonomorphic(name, sv, 0, j)
    return np.asarray([sv[n][0] for n in STATS], float)


def normalize(raw):
    import diploshic.fvTools as fv
    assert raw.shape == (12, 11)
    return np.asarray([fv.normalizeFeatureVec(x.tolist()) for x in raw], float).reshape(132)


def vector(pp, g, mask):
    assert len(mask) == 550000
    pp, g, mask = filter_observations(pp, g, mask)
    return normalize(raw_subwindows(pp, g, mask))


def rate_from_quantile(u, background):
    p = background['rate_prior']
    if p['kind'] == 'upper_truncated_exponential':
        mean, multiple = p['mean_parameter'], p['upper_multiple']
        original_multiple = p.get('retain_below_original_upper_multiple')
        if original_multiple is not None:
            original_mass = -np.expm1(-original_multiple)
            retained_fraction = (-np.expm1(-multiple)) / original_mass
            if float(u) <= retained_fraction:
                return float(-mean * np.log1p(-float(u) * original_mass))
            u = (float(u) - retained_fraction) / (1 - retained_fraction)
        return float(-mean * np.log1p(-float(u) * (-np.expm1(-multiple))))
    if p['kind'] == 'legacy_upper_truncated_lognormal':
        from scipy.special import ndtr, ndtri
        mean, sd, multiple = p['mean_parameter'], p['natural_log_SD'], p['upper_multiple']
        f = ndtr((np.log(multiple) + sd * sd / 2) / sd)
        return float(mean * np.exp(sd * ndtri(float(u) * f) - sd * sd / 2))
    raise ValueError(p)


def effective_r_mean(prior):
    if prior['kind'] == 'upper_truncated_exponential':
        c = prior['upper_multiple']
        return float(prior['mean_parameter'] * (1 - c / np.expm1(c)))
    from scipy.special import ndtr
    sd, c = prior['natural_log_SD'], prior['upper_multiple']
    z = (np.log(c) + sd * sd / 2) / sd
    return float(prior['mean_parameter'] * ndtr(z - sd) / ndtr(z))
