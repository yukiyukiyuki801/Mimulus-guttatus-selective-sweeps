#!/usr/bin/env python3
"""C4b neutral adequacy. Raw summary statistics per 550-kb window, computed identically for
(a) empirical genome-wide windows (non-overlapping 550-kb tiles of the C5-rebuilt group observations, all windows, sweeps included) and
(b) simulated neutral replicates (A = v1 timing, A2 = FSC-split timing), after the same observation step (donor callable mask + donor
missingness + 941 filter_observations). Statistics: pi and Watterson theta per callable bp, Tajima's D, folded singleton fraction,
inbreeding coefficient F = 1 - Hobs/Hexp, mean genotype r^2 for SNP pairs 1-5 kb apart. Groups: der pooled and anc core samples of
North and South (same sample sizes as the empirical groups). Usage: c4b_neutral_adequacy.py empirical [groups] | sim [subdir glob]. Coast groups added 14 Nov 2026. Run with diploshic_env."""
import glob, json, sys, numpy as np, pandas as pd
sys.path.insert(0, '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/software')
import c4b_common as C
W = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112'
def stats(pp, g, mask, rng):
    L = int(mask.sum())
    if len(pp) < 10 or L < 1000: return None
    valid = ((g >= 0) & (g <= 1)).all(2); n = 2 * valid.sum(1); k = np.where(valid[:, :, None], g, 0).sum((1, 2))
    p = k / n; pi = (2 * p * (1 - p) * n / (n - 1)).sum() / L
    nm = int(np.median(n)); a1 = (1 / np.arange(1, nm)).sum(); a2 = (1 / np.arange(1, nm) ** 2).sum(); S = len(pp)
    tw = S / a1 / L
    b1 = (nm + 1) / (3 * (nm - 1)); b2 = 2 * (nm ** 2 + nm + 3) / (9 * nm * (nm - 1)); c1 = b1 - 1 / a1; c2 = b2 - (nm + 2) / (a1 * nm) + a2 / a1 ** 2
    e1, e2 = c1 / a1, c2 / (a1 ** 2 + a2); D = (pi * L - S / a1) / np.sqrt(e1 * S + e2 * S * (S - 1))
    mc = np.minimum(k, n - k); sing = float((mc == 1).mean())
    het = ((g[:, :, 0] != g[:, :, 1]) & valid).sum(1) / valid.sum(1); hexp = 2 * p * (1 - p)
    F = 1 - het.sum() / hexp.sum()
    dos = np.where(valid, g.sum(2), np.nan); r2 = []
    idx = rng.integers(0, len(pp), 3000)
    for i in idx:
        j = np.searchsorted(pp, [pp[i] + 1000, pp[i] + 5000])
        if j[1] > j[0]:
            jj = rng.integers(j[0], j[1]); a, b = dos[i], dos[jj]; ok = ~np.isnan(a) & ~np.isnan(b)
            if ok.sum() > 5 and a[ok].std() > 0 and b[ok].std() > 0: r2.append(np.corrcoef(a[ok], b[ok])[0, 1] ** 2)
    return dict(pi=pi, thetaW=tw, tajD=D, singleton_frac=sing, Fis=F, r2_1_5kb=float(np.mean(r2)) if r2 else np.nan, S=S, L=L)
mode = sys.argv[1]; rng = np.random.default_rng(20261115); rows = []
G = {'north_der_node968': 'north', 'north_anc_node672': 'north', 'south_der_node1194': 'south', 'south_anc_node1145_noSCH': 'south',
     'coast_der_node1057': 'coast', 'coast_anc_node997': 'coast'}
if mode == 'empirical' and len(sys.argv) > 2: G = {k: v for k, v in G.items() if k in sys.argv[2].split(',')}
if mode == 'empirical':
    for grp in G:
        for f in sorted(glob.glob(f'{W}/work/c5/{grp}.Chr_*.obs.npz')):
            z = np.load(f); Lc = int(z['length']); pos = z['positions']; gen = z['genotypes']; mk = np.unpackbits(z['mask_packed'])[:Lc].astype(bool)
            for st in range(0, Lc - 550000, 550000):
                a, b = np.searchsorted(pos, [st, st + 550000])
                pp, g, m = C.feat(grp).filter_observations(pos[a:b] - st, gen[a:b], mk[st:st + 550000])
                s = stats(pp, g, m, rng)
                if s: rows.append(dict(source='empirical', group=grp, chrom=f.split('.')[1], start=st, **s))
    pd.DataFrame(rows).to_csv(f'{W}/results/C4b_adequacy_empirical_windows' + ('' if len(sys.argv) <= 2 else '_' + sys.argv[2].replace(',', '_')) + '.tsv', sep='\t', index=False)
else:
    subs = [sys.argv[2]] if len(sys.argv) > 2 else ['A', 'A2']; pat = sys.argv[3] if len(sys.argv) > 3 else '*.npz'
    for sub in subs:
        for fn in sorted(glob.glob(f'{W}/work/c4b/{sub}/{pat}')):
            z = np.load(fn); P = json.loads(str(z['params'])); Gm = z['G']; pos = z['pos']
            r2 = np.random.default_rng(P['seed'] + 7); ind = {int(k): v for k, v in P['ind_index'].items()}
            ss = C.sample_sets(P['region'], r2, ind)
            for name in ['der_pooled', 'anc_core']:
                grp, ids = ss[name]; cols = np.array([[2 * i, 2 * i + 1] for i in ids]).ravel(); hap = Gm[:, cols]
                d = C.donors(grp)[int(r2.integers(len(C.donors(grp))))]
                with np.load(d['path']) as q:
                    eg = q['genotypes']; mask = np.unpackbits(q['callable_mask_packed'])[:550000].astype(bool)
                nn = hap.shape[1] // 2; eg = eg[:, :nn, :]
                ok = (pos >= 0) & (pos < 550000); p2, h2 = pos[ok], hap[ok]; u = np.r_[True, np.diff(p2) > 0]; p2, h2 = p2[u], h2[u]
                keep = mask[p2]; pp, h = p2[keep].astype(np.int32), h2[keep]; g = h.reshape(len(h), nn, 2).astype(np.int8)
                if len(g): g[(eg[np.arange(len(g)) % len(eg)] < 0).any(2)] = -1
                pp, g, m = C.feat(grp).filter_observations(pp, g, mask)
                s = stats(pp, g, m, r2)
                if s: rows.append(dict(source=sub, file=fn.split('/')[-1], region=P['region'], set=name, group=grp,
                                       **{('par_' + k): v for k, v in P.items() if isinstance(v, (int, float))}, **s))
    outp = f'{W}/results/C4b_adequacy_sim_neutral.tsv' if len(sys.argv) <= 2 else f"{W}/work/c4b/stats_{subs[0]}_{pat.replace('*', 'X').replace('.npz', '')}.tsv"
    pd.DataFrame(rows).to_csv(outp, sep='\t', index=False)
print(mode, len(rows))
