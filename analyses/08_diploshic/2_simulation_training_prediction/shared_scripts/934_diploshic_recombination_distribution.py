#!/usr/bin/env python3
"""A true upper-truncated lognormal, retaining valid historical quantiles.

This is rejection/resampling expressed as a deterministic measure-preserving
map: accepted U<=F(max) stay unchanged; rejected tail U values are mapped
uniformly back onto [0,F(max)]. Both components have the same truncated law.
It is NOT winsorization and does not introduce a point mass at the cutoff.
"""
import math
from scipy.special import ndtr, ndtri


def rate_from_quantile(u, background):
    mean=float(background['r_mean']);sd=float(background['r_log_SD'])
    policy=background.get('r_truncation')
    q=float(u)
    if policy:
        assert policy['kind']=='upper_truncated_lognormal'
        assert policy['quantile_mapping']=='retain_below_bound_resample_tail'
        multiple=float(policy['upper_multiple']);assert multiple>0
        cutoff=float(ndtr((math.log(multiple)+sd*sd/2)/sd))
        if q>cutoff:q=cutoff*(q-cutoff)/(1-cutoff)
        assert 0<=q<=cutoff
    # scipy's ndtri form matches the original native generator exactly.
    import numpy as np
    result=float(mean*np.exp(sd*ndtri(q)-sd*sd/2))
    if policy:assert result<=mean*multiple*(1+1e-12)
    return result


def effective_mean(background):
    policy=background.get('r_truncation')
    if not policy:return float(background['r_mean'])
    sd=float(background['r_log_SD']);m=float(policy['upper_multiple'])
    z=(math.log(m)+sd*sd/2)/sd
    return float(background['r_mean']*ndtr(z-sd)/ndtr(z))
