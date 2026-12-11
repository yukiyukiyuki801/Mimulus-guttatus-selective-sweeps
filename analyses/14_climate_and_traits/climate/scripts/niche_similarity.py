#!/usr/bin/env python3
"""similarity of current core (ancestral) and derived sites to the LGM refugial niche, and local
niche change in PCA-env space. WorldClim 1.4 only (current and LGM 3-GCM mean, 5 arc-min, project layers), no ice mask.
PCA-env (Broennimann et al. 2012, Glob Ecol Biogeogr 21:481): PCA on standardized climate of ALL cells of the regional grid in both
periods pooled (common climate space for present and LGM); variables = the ENM set bio5, bio6, bio12, bio15, bio8, bio18; PC1-PC2 kept
(variance reported); a full-PC (6-D) standardized version is also reported.
Refugial niche = LGM PC scores of the refugium cells from refugia_enm.R (MaxEnt hindcast, P10 threshold), for each clade (own-clade
refugium) and for the merged guttatus model. For every sampling site (present climate):
  centroid  = Euclidean distance (PC1-2) to the refugial-niche centroid
  mahal     = Mahalanobis distance (PC1-2) to the refugial cloud
  density   = Gaussian kernel density of the refugial cloud at the site (scipy gaussian_kde, Scott bandwidth), scaled by its maximum on
              a 200 x 200 PC grid (0-1; high = site climate typical of the refugium)
  local     = in-situ change: Euclidean PC1-2 distance between the site's present and LGM scores (same cell, no mask)
Group level (six focal groups): core vs derived site medians per clade (Mann-Whitney), and Schoener's D (ecospat-style kernel densities
on the PC grid) between the refugial niche and the present niche of core sites, and of derived sites.
Population level: per-population hard share (n = 8, raw, current rules; results/population_hardshare_niche.tsv) vs each measure averaged
over the population's samples, Spearman per clade and classifier.
Output: results/similarity_sites.tsv, similarity_group_tests.tsv, similarity_schoenerD.tsv, similarity_population_correlations.tsv,
pca_env_loadings.tsv"""
import os, json, numpy as np, pandas as pd
from osgeo import gdal
from scipy.stats import gaussian_kde, mannwhitneyu, spearmanr
D = os.path.dirname(os.path.abspath(__file__)); WC = f'{os.path.dirname(D)}/enm/climate/worldclim_5m/derived'
VARS = [5, 6, 12, 15, 8, 18]
def stack(f):
    ds = gdal.Open(f); A = np.stack([ds.GetRasterBand(k).ReadAsArray().astype(float) for k in VARS], -1)
    return A, ds.GetGeoTransform()
cur, gt = stack(f'{WC}/current_bio1_19_5m.tif'); lgm, _ = stack(f'{WC}/lgm_CCSM4_MIROC-ESM_MPI-ESM-P_mean_bio1_19_5m.tif')
for A in (cur, lgm): A[A < -1e30] = np.nan
okc = np.isfinite(cur).all(-1); okl = np.isfinite(lgm).all(-1)
X = np.vstack([cur[okc], lgm[okl]]); mu, sd = X.mean(0), X.std(0); Z = (X - mu) / sd
U_, S_, Vt = np.linalg.svd(Z - Z.mean(0), full_matrices=False); var = S_ ** 2 / (S_ ** 2).sum()
zc = Z.mean(0)
def pcs(A): return ((A - mu) / sd - zc) @ Vt.T
pd.DataFrame(Vt.T, index=[f'bio{v}' for v in VARS], columns=[f'PC{i+1}' for i in range(len(VARS))]).assign().to_csv(f'{D}/results/pca_env_loadings.tsv', sep='\t')
print('PCA-env variance explained:', np.round(var, 3))
pd.DataFrame({'PC': [f'PC{i+1}' for i in range(len(var))], 'variance': var}).to_csv(f'{D}/results/pca_env_variance.tsv', sep='\t', index=False)
rng_ = np.random.default_rng(1); bg = pcs(X[rng_.choice(len(X), 20000, replace=False)])[:, :2]
pd.DataFrame(bg, columns=['PC1', 'PC2']).assign(period=['present'] * 0 + ['background'] * len(bg)).to_csv(f'{D}/results/pca_env_background_sample.tsv', sep='\t', index=False)
x0, dx, _, y0, _, dy = gt
def cell(lon, lat): return int((lat - y0) / dy), int((lon - x0) / dx)
# refugial clouds
REF = {}
for s in ['northern', 'southern']:   # Coast and merged dropped (user)
    f = f'{D}/refugia/best_{s}_refugium_lgm_P10_nonextrap.tif'   # tuned common-setting MaxEnt, non-extrapolated refugium
    if not os.path.exists(f): print('missing', f); continue
    ds = gdal.Open(f); r = ds.GetRasterBand(1).ReadAsArray(); assert r.shape == okl.shape
    REF[s] = pcs(lgm[(r == 1) & okl])
for s_, c_ in REF.items():   # refugial clouds for plotting (up to 5,000 cells each)
    k_ = np.random.default_rng(2).choice(len(c_), min(5000, len(c_)), replace=False)
    pd.DataFrame(c_[k_, :2], columns=['PC1', 'PC2']).assign(clade=s_).to_csv(f'{D}/results/pca_env_refugium_{s_}.tsv', sep='\t', index=False)
# grid for densities and Schoener's D
allpc = pcs(X)[:, :2]; lo, hi = allpc.min(0), allpc.max(0)
gx, gy = np.meshgrid(np.linspace(lo[0], hi[0], 200), np.linspace(lo[1], hi[1], 200)); G = np.vstack([gx.ravel(), gy.ravel()])
KDE = {s: gaussian_kde(c[:, :2].T) for s, c in REF.items()}; KMAX = {s: KDE[s](G).max() for s in REF}
S = pd.read_csv(f'{D}/sites.tsv', sep='\t', keep_default_na=False)
meta = pd.read_csv(f'{os.path.dirname(D)}/selection_scans/population_sweeps_existing_classifiers_20261114/design/sample_metadata_662.tsv', sep='\t')
S = S.merge(meta[['BAM', 'iqtree_three_clade']], on='BAM', how='left')
rows = []
for r in S.itertuples():
    i, j = cell(r.lon, r.lat)
    if not (0 <= i < cur.shape[0] and 0 <= j < cur.shape[1]) or not okc[i, j]: rows.append({}); continue
    pc = pcs(cur[i, j]); rec = dict(PC1=pc[0], PC2=pc[1])
    if okl[i, j]:
        pl = pcs(lgm[i, j]); rec.update(LGM_PC1=pl[0], LGM_PC2=pl[1], local_pc12=float(np.hypot(*(pc[:2] - pl[:2]))), local_all6=float(np.linalg.norm(pc - pl)))
    for s, c in REF.items():
        c2 = c[:, :2]; ce = c2.mean(0); C = np.cov(c2.T); d = pc[:2] - ce
        rec[f'centroid_{s}'] = float(np.hypot(*d)); rec[f'mahal_{s}'] = float(np.sqrt(d @ np.linalg.solve(C, d)))
        rec[f'density_{s}'] = float(KDE[s](pc[:2].reshape(2, 1))[0] / KMAX[s])
    rows.append(rec)
S = pd.concat([S.reset_index(drop=True), pd.DataFrame(rows)], axis=1)
for m in ['centroid', 'mahal', 'density']:   # own-clade refugium per sample
    S[f'{m}_own'] = [r.get(f'{m}_{c}', np.nan) if isinstance(c, str) else np.nan for r, c in zip(S.to_dict('records'), S.iqtree_three_clade)]
S.to_csv(f'{D}/results/similarity_sites.tsv', sep='\t', index=False)
X6 = S[S.group != ''].drop_duplicates(['group', 'lon', 'lat']).copy()
X6['clade'] = X6.group.str.split('_').str[0]; X6['role'] = np.where(X6.group.str.contains('_der_'), 'derived', 'core')
cmap = {'north': 'northern', 'south': 'southern', 'coast': 'coastal'}
T = []
for c in ['north', 'south']:
    for m in ['local_pc12', 'local_all6'] + [f'{a}_{cmap[c]}' for a in ['centroid', 'mahal', 'density']]:
        if m not in X6: continue
        a = X6[(X6.clade == c) & (X6.role == 'core')][m].dropna(); d = X6[(X6.clade == c) & (X6.role == 'derived')][m].dropna()
        T.append(dict(clade=c, measure=m.replace(cmap[c], 'own'), core_median=round(a.median(), 3), derived_median=round(d.median(), 3),
                      core_sites=len(a), derived_sites=len(d), MannWhitney_p=round(mannwhitneyu(a, d).pvalue, 4) if len(a) and len(d) else np.nan))
T = pd.DataFrame(T); T.to_csv(f'{D}/results/similarity_group_tests.tsv', sep='\t', index=False)
def dens(points):
    k = gaussian_kde(points.T); z = k(G); return z / z.sum()
SD = []
for c in ['north', 'south']:
    for refset in [cmap[c]]:
        if refset not in REF: continue
        zr = dens(REF[refset][:, :2])
        for role in ['core', 'derived']:
            pts = X6[(X6.clade == c) & (X6.role == role)][['PC1', 'PC2']].dropna().values
            if len(pts) < 3: continue
            SD.append(dict(clade=c, refugium='own' if refset != 'merged' else 'merged', role=role, sites=len(pts), schoener_D=round(1 - .5 * np.abs(zr - dens(pts)).sum(), 3)))
SD = pd.DataFrame(SD); SD.to_csv(f'{D}/results/similarity_schoenerD.tsv', sep='\t', index=False)
# population level
U = pd.read_csv(f'{D}/results/population_hardshare_niche.tsv', sep='\t'); U = U[U.design == 'n8']
sets = json.load(open(f'{os.path.dirname(D)}/selection_scans/population_sweeps_existing_classifiers_20261114/design/unit_sets.json'))
mem = {}
for s in sets:
    if s['kind'] == 'unit' and s['design'] == 'n8': mem.setdefault((s['unit'], s['clade3']), set()).update(s['samples'])
byb = S.set_index('BAM')
PC = []
for (cl, role), x in U.groupby(['clade3', 'role']):
    for m in ['local_pc12'] + [f'{a}_own' for a in ['centroid', 'mahal', 'density']]:
        v = [byb.loc[list(mem.get((u, cl), [])), m].astype(float).mean() if (u, cl) in mem else np.nan for u in x.unit]
        z = pd.DataFrame({'v': v, 'h': x.hard_share.values}).dropna()
        if len(z) >= 5:
            r = spearmanr(z.v, z.h); PC.append(dict(clade=cl, classifier=role, measure=m, populations=len(z), rho=round(r.correlation, 3), p=round(r.pvalue, 4)))
PC = pd.DataFrame(PC); PC.to_csv(f'{D}/results/similarity_population_correlations.tsv', sep='\t', index=False)
pd.set_option('display.width', 220); print(T.to_string(index=False)); print(SD.to_string(index=False)); print(PC[PC.clade != 'coastal'].to_string(index=False))
