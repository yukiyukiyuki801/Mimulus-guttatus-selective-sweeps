#!/usr/bin/env python3
"""One consistent WorldClim basis for every ancestral-vs-derived climate comparison (user: WorldClim
only, no CHELSA). Data, PCA and in-situ change are exactly those of ../niche_similarity.py (WorldClim 1.4 present and LGM 3-GCM mean,
5 arc-min; bio5, bio6, bio8, bio12, bio15, bio18; PCA-env on all regional cells of both periods pooled; in-situ change = PC1-2 distance
between present and LGM scores of the same cell, no ice mask). Units: the 313 population IDs of the 662 retained M. guttatus plants
(as in the present-climate figure), and for tests one observation per unique WorldClim cell within each group (cells shared by both
groups of a clade dropped). Test: two-sided Wilcoxon rank-sum (Mann-Whitney U); Benjamini-Hochberg across all 21 tests
(3 clades x [6 present variables + in-situ change]). Outputs results/*.tsv."""
import os, numpy as np, pandas as pd
from osgeo import gdal
from scipy.stats import mannwhitneyu
from scipy.stats import false_discovery_control
H = os.path.dirname(os.path.abspath(__file__)); D = os.path.dirname(H); WC = f'{os.path.dirname(D)}/enm/climate/worldclim_5m/derived'
VARS = [5, 6, 12, 15, 8, 18]
def stack(f):
    ds = gdal.Open(f); A = np.stack([ds.GetRasterBand(k).ReadAsArray().astype(float) for k in VARS], -1); return A, ds.GetGeoTransform()
cur, gt = stack(f'{WC}/current_bio1_19_5m.tif'); lgm, _ = stack(f'{WC}/lgm_CCSM4_MIROC-ESM_MPI-ESM-P_mean_bio1_19_5m.tif')
for A in (cur, lgm): A[A < -1e30] = np.nan
okc = np.isfinite(cur).all(-1); okl = np.isfinite(lgm).all(-1)
X = np.vstack([cur[okc], lgm[okl]]); mu, sd = X.mean(0), X.std(0); Z = (X - mu) / sd
U_, S_, Vt = np.linalg.svd(Z - Z.mean(0), full_matrices=False); var = S_ ** 2 / (S_ ** 2).sum(); zc = Z.mean(0)
pcs = lambda A: ((A - mu) / sd - zc) @ Vt.T
ref = pd.read_csv(f'{D}/results/pca_env_loadings.tsv', sep='\t', index_col=0)
sgn = np.sign((Vt.T[:, :2] * ref[['PC1', 'PC2']].values).sum(0)); assert np.allclose(np.abs(Vt.T[:, :2]), np.abs(ref[['PC1', 'PC2']].values), atol=1e-6)
x0, dx, _, y0, _, dy = gt
meta = pd.read_csv(f'{D}/results/insitu_sites_worldclim_nomask.tsv', sep='\t', dtype={'PopID': str}, keep_default_na=False)
meta = meta[(meta.final_guttatus662_keep == 'yes') & (meta.final_classification == 'guttatus')]; assert len(meta) == 662
LAB = {'north_anc_node672': 'North ancestral', 'north_der_node968': 'North derived', 'coast_anc_node997': 'Coast ancestral',
       'coast_der_node1057': 'Coast derived', 'south_anc_node1145_noSCH': 'South ancestral', 'south_der_node1194': 'South derived'}
rows = []
for pid, p in meta.groupby('PopID'):
    ll = p[['lat', 'lon']].drop_duplicates(); assert len(ll) == 1
    foc = sorted(set(p.group) & set(LAB)); assert len(foc) <= 1
    lat, lon = ll.iloc[0]; i, j = int((lat - y0) / dy), int((lon - x0) / dx)
    rec = dict(PopID=pid, lat=lat, lon=lon, group=LAB[foc[0]] if foc else 'Other guttatus', n_samples=len(p), cell=f'{i}_{j}')
    if okc[i, j]:
        pc = pcs(cur[i, j]) * np.r_[sgn, np.ones(4)]
        rec.update({f'present_bio{v}': cur[i, j, k] for k, v in enumerate(VARS)}); rec.update(PC1=pc[0], PC2=pc[1])
        if okl[i, j]:
            pl = pcs(lgm[i, j]) * np.r_[sgn, np.ones(4)]
            rec.update({f'lgm_bio{v}': lgm[i, j, k] for k, v in enumerate(VARS)})
            rec.update(LGM_PC1=pl[0], LGM_PC2=pl[1], insitu_change_PC12=float(np.hypot(*(pc[:2] - pl[:2]))))
    rows.append(rec)
P = pd.DataFrame(rows); assert len(P) == 313
os.makedirs(f'{H}/results', exist_ok=True)
P.to_csv(f'{H}/results/worldclim_population_climate.tsv', sep='\t', index=False)
pd.DataFrame({'PC': ['PC1', 'PC2'], 'variance': var[:2]}).to_csv(f'{H}/results/worldclim_pca_variance.tsv', sep='\t', index=False)
cor = pd.DataFrame({'variable': [f'bio{v}' for v in VARS],
                    'cor_PC1': [np.corrcoef(Z[:, k], (Z - zc) @ Vt[0] * sgn[0])[0, 1] for k in range(6)],
                    'cor_PC2': [np.corrcoef(Z[:, k], (Z - zc) @ Vt[1] * sgn[1])[0, 1] for k in range(6)]})
cor.to_csv(f'{H}/results/worldclim_pca_loading_correlations.tsv', sep='\t', index=False)
T = []
for c in ['North', 'Coast', 'South']:
    for m in [f'present_bio{v}' for v in VARS] + ['insitu_change_PC12']:
        a = P[(P.group == f'{c} ancestral') & P[m].notna()].drop_duplicates('cell'); b = P[(P.group == f'{c} derived') & P[m].notna()].drop_duplicates('cell')
        sh = set(a.cell) & set(b.cell); a = a[~a.cell.isin(sh)]; b = b[~b.cell.isin(sh)]
        u = mannwhitneyu(b[m], a[m], alternative='two-sided')
        T.append(dict(clade=c, measure=m, n_pop_anc=(P.group == f'{c} ancestral').sum(), n_pop_der=(P.group == f'{c} derived').sum(),
                      n_cell_anc=len(a), n_cell_der=len(b), shared_cells_dropped=len(sh), median_anc=a[m].median(), median_der=b[m].median(),
                      rank_biserial_der_minus_anc=2 * u.statistic / (len(a) * len(b)) - 1, U=u.statistic, p=u.pvalue))
T = pd.DataFrame(T); T['q_BH'] = false_discovery_control(T.p.values, method='bh')
T.to_csv(f'{H}/results/worldclim_anc_der_tests.tsv', sep='\t', index=False)
print('variance', var[:2].round(3)); print(T.round(4).to_string())
