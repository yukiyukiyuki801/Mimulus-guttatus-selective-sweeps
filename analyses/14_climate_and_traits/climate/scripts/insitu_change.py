#!/usr/bin/env python3
"""user-requested version: LGM-to-present climate change AT EACH SAMPLING SITE (no refugial
movement). All 382 unique sampling coordinates (all 939 samples; group / species / PopID kept for summaries).
Climate: present = CHELSA v1.2 BIO (1979-2013); LGM (~21 ka) = mean of CHELSA-PMIP3 CCSM4, MIROC-ESM, MPI-ESM-P (single-GCM values
kept as sensitivity). Units converted to common units: temperatures degC (present /10; LGM /10 - 273.15), bio04 /100 (sd x100 in both),
precipitation mm (LGM /10), bio15 % (LGM /10). Layers cropped to lon -170..-100, lat 24..66 at 2.5 arc-min (crop.sbatch).
Ice at the LGM: CHELSA-TraCE21k 20 ka glacier surface (glz) present in the cell. For sites under ice or without valid LGM land climate,
the LGM climate is the mean of the 5 nearest ice-free cells with valid LGM climate (distance on a sphere); that distance is reported.
Change = standardized Euclidean distance between present and LGM climate (each variable scaled by its SD across present-day sites);
variable sets all7 (bio01,04,05,06,12,15,17) and temperature4 (bio01,04,05,06). Raw per-variable differences are also written.
Second source (user request): WorldClim 1.4 present + LGM 3-GCM mean from the existing ENM layers (5 arc-min), same TraCE ice mask
warped to that grid. Args: chelsa | worldclim, then mask | nomask (nomask = LGM value at the site even if under ice; only invalid cells use nearest). Outputs: results/insitu_{sites,group_summary,tests}_<source>.tsv"""
import os, numpy as np, pandas as pd
from osgeo import gdal
from scipy.spatial import cKDTree
from scipy.stats import mannwhitneyu
D = os.path.dirname(os.path.abspath(__file__)); R = f'{D}/rasters'; os.makedirs(f'{D}/results', exist_ok=True)
V = ['01', '04', '05', '06', '12', '15', '17']; GCM = ['CCSM4', 'MIROC-ESM', 'MPI-ESM-P']
TEMP = {'01', '05', '06'}; PREC = {'12', '17'}
def read(f):
    ds = gdal.Open(f); a = ds.GetRasterBand(1).ReadAsArray().astype(float); nd = ds.GetRasterBand(1).GetNoDataValue()
    if nd is not None: a[a == nd] = np.nan
    return a, ds.GetGeoTransform()
def conv_present(v, a): return a / 10 if v in TEMP else a / 100 if v == '04' else a
def conv_lgm(v, a): return a / 10 - 273.15 if v in TEMP else a / 100 if v == '04' else a / 10 if (v in PREC or v == '15') else a
import sys
SRC = sys.argv[1] if len(sys.argv) > 1 else 'chelsa'
pres, lgm, lgm_g = {}, {}, {}
if SRC == 'chelsa':
    GCMS = GCM
    for v in V:
        a, gt = read(f'{R}/present_bio{v}.tif'); pres[v] = conv_present(v, a)
        st = [conv_lgm(v, read(f'{R}/lgm_{g}_bio{v}.tif')[0]) for g in GCM]; lgm_g[v] = st; lgm[v] = np.nanmean(np.stack(st), 0)
    ice, gti = read(f'{R}/ice_glz_20ka.tif')
else:   # WorldClim 1.4 (existing ENM layers, signed-header fixed): temps degC x10, bio04 sd x100, precip mm, bio15 %; LGM = 3-GCM mean only
    GCMS = []
    WC = f'{os.path.dirname(D)}/enm/climate/worldclim_5m/derived'
    def band(f, k):
        ds = gdal.Open(f); a = ds.GetRasterBand(k).ReadAsArray().astype(float); nd = ds.GetRasterBand(k).GetNoDataValue()
        if nd is not None: a[a == nd] = np.nan
        return a, ds.GetGeoTransform()
    for v in V:
        k = int(v); sc = (lambda x: x / 10) if v in TEMP else (lambda x: x / 100) if v == '04' else (lambda x: x)
        a, gt = band(f'{WC}/current_bio1_19_5m.tif', k); pres[v] = sc(a)
        b_, _ = band(f'{WC}/lgm_CCSM4_MIROC-ESM_MPI-ESM-P_mean_bio1_19_5m.tif', k); lgm[v] = sc(b_); lgm_g[v] = []
    ice, gti = read(f'{R}/ice_glz_20ka_on_worldclim_grid.tif')
ice = np.isfinite(ice) & (ice > -32000)
MASK = (sys.argv[2] if len(sys.argv) > 2 else 'mask') == 'mask'   # nomask: use the LGM value at the site cell even under ice
ice_used = ice if MASK else np.zeros_like(ice, bool)
assert ice.shape == pres['01'].shape and np.allclose(gti, gt)
ny, nx = pres['01'].shape; x0, dx, _, y0, _, dy = gt
lon_c = x0 + dx * (np.arange(nx) + .5); lat_c = y0 + dy * (np.arange(ny) + .5)
valid = ~ice_used & np.all([np.isfinite(lgm[v]) for v in V], 0)
LON, LAT = np.meshgrid(lon_c, lat_c)
def xyz(lon, lat):
    lo, la = np.radians(lon), np.radians(lat); return np.column_stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
tree = cKDTree(xyz(LON[valid], LAT[valid])); vy, vx = np.nonzero(valid)
S = pd.read_csv(f'{D}/sites.tsv', sep='\t', keep_default_na=False)
meta = pd.read_csv(f'{os.path.dirname(D)}/metadata/939_with_population_names_with_adaptive_5_zone.reclassified.corrected_guttatus662.csv', encoding='utf-8-sig',
                   usecols=['BAM', 'final_classification', 'final_guttatus662_keep', 'new_pop'], keep_default_na=False)
S = S.merge(meta, on='BAM', how='left')
U = S[['lon', 'lat']].drop_duplicates().reset_index(drop=True)
rows = []
for r in U.itertuples():
    i = int((r.lat - y0) / dy); j = int((r.lon - x0) / dx)
    rec = dict(lon=r.lon, lat=r.lat, ice_lgm=bool(ice[i, j]), ice_mask_applied=MASK)
    for v in V: rec[f'present_bio{v}'] = pres[v][i, j]
    if valid[i, j]:
        cells = [(i, j)]; rec['lgm_source'] = 'site_cell'; rec['lgm_nearest_km'] = 0.0
    else:
        d, k = tree.query(xyz(np.array([r.lon]), np.array([r.lat])), k=5)
        cells = [(vy[q], vx[q]) for q in k[0]]; rec['lgm_source'] = 'nearest5_icefree'; rec['lgm_nearest_km'] = float(2 * np.arcsin(d[0].mean() / 2) * 6371)
    for v in V:
        rec[f'lgm_bio{v}'] = float(np.mean([lgm[v][a, b] for a, b in cells]))
        for g, st in zip(GCMS, lgm_g[v]): rec[f'lgm_{g}_bio{v}'] = float(np.nanmean([st[a, b] for a, b in cells]))
    rows.append(rec)
U = pd.DataFrame(rows)
if U[[f'present_bio{v}' for v in V]].isna().any().any():
    print('WARNING: sites without present climate (coastal cells):', int(U[[f'present_bio{v}' for v in V]].isna().any(axis=1).sum()))
sd = {v: U[f'present_bio{v}'].std() for v in V}
for name, vs in [('all7', V), ('temperature4', ['01', '04', '05', '06'])]:
    U[f'change_{name}'] = np.sqrt(sum(((U[f'present_bio{v}'] - U[f'lgm_bio{v}']) / sd[v]) ** 2 for v in vs))
    for g in GCMS: U[f'change_{name}_{g}'] = np.sqrt(sum(((U[f'present_bio{v}'] - U[f'lgm_{g}_bio{v}']) / sd[v]) ** 2 for v in vs))
for v in V: U[f'delta_bio{v}'] = U[f'present_bio{v}'] - U[f'lgm_bio{v}']
S = S.merge(U, on=['lon', 'lat'], how='left')
S.to_csv(f'{D}/results/insitu_sites_{SRC}_{"mask" if MASK else "nomask"}.tsv', sep='\t', index=False)
X = S[S.group != ''].drop_duplicates(['group', 'lon', 'lat']).copy()
X['clade'] = X.group.str.split('_').str[0]; X['role'] = np.where(X.group.str.contains('_der_'), 'derived', 'ancestral')
A = X.groupby(['clade', 'role']).agg(sites=('lon', 'size'), ice_lgm=('ice_lgm', 'sum'), nearest_km_median=('lgm_nearest_km', 'median'),
                                     change_all7=('change_all7', 'median'), change_temperature4=('change_temperature4', 'median'),
                                     dT_annual=('delta_bio01', 'median'), dTmin=('delta_bio06', 'median'), dTmax=('delta_bio05', 'median'),
                                     dPrecip=('delta_bio12', 'median')).round(2).reset_index()
A.to_csv(f'{D}/results/insitu_group_summary_{SRC}_{"mask" if MASK else "nomask"}.tsv', sep='\t', index=False)
T = []
for c in ['north', 'south', 'coast']:
    for m in ['change_all7', 'change_temperature4'] + [f'change_all7_{g}' for g in GCMS]:
        a = X[(X.clade == c) & (X.role == 'ancestral')][m].dropna(); d = X[(X.clade == c) & (X.role == 'derived')][m].dropna()
        p = mannwhitneyu(a, d).pvalue if len(a) and len(d) else np.nan
        T.append(dict(clade=c, measure=m, anc_median=round(a.median(), 2), der_median=round(d.median(), 2), anc_sites=len(a), der_sites=len(d), MannWhitney_p=round(p, 4)))
T = pd.DataFrame(T); T.to_csv(f'{D}/results/insitu_tests_{SRC}_{"mask" if MASK else "nomask"}.tsv', sep='\t', index=False)
pd.set_option('display.width', 220); print(A.to_string(index=False)); print(T.to_string(index=False))
G = S[S.final_guttatus662_keep.astype(str).str.lower().isin(['true', 'yes', '1', 'keep'])].drop_duplicates(['lon', 'lat'])
print('all guttatus sites:', len(G), 'median change_all7', round(G.change_all7.median(), 2), 'under ice', int(G.ice_lgm.sum()))
