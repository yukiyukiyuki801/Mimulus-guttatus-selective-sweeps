"""s24 (24 Nov 2026): per-individual nasutus ancestry (s21 f4-ratio) vs geography and focal group.
Distance = great-circle km to the nearest sampled nasutus site (s22_nasutus_sites.tsv). Tests: South der vs South anc (Mann-Whitney),
Spearman correlation of ancestry with distance (all South individuals). Population means for the map."""
import csv, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
D = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113'
T = pd.read_csv(f'{D}/results/s21_individual_nasutus_f4ratio.tsv', sep='\t')
meta = pd.DataFrame(list(csv.DictReader(open('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/metadata/939_with_population_names_with_adaptive_5_zone.reclassified.corrected_guttatus662.csv', encoding='utf-8-sig'))))[['BAM', 'PopID', 'Lat', 'Long']]
T = T.merge(meta.rename(columns={'BAM': 'sample'}), on='sample', how='left'); T['Lat'] = pd.to_numeric(T.Lat, errors='coerce'); T['Long'] = pd.to_numeric(T.Long, errors='coerce')
N = pd.read_csv(f'{D}/results/s22_nasutus_sites.tsv', sep='\t').dropna()
def hav(la1, lo1, la2, lo2):
    la1, lo1, la2, lo2 = map(np.radians, (la1, lo1, la2, lo2)); a = np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin((lo2 - lo1) / 2) ** 2
    return 6371 * 2 * np.arcsin(np.sqrt(a))
T['km_to_nasutus'] = [hav(r.Lat, r.Long, N.lat.values, N.lon.values).min() if np.isfinite(r.Lat) else np.nan for r in T.itertuples()]
T.to_csv(f'{D}/results/s24_individual_nasutus_ancestry_geography.tsv', sep='\t', index=False)
d, a = T[T.focal_group == 'south_der_node1194'].nasutus_f4_ratio, T[T.focal_group == 'south_anc_node1145_noSCH'].nasutus_f4_ratio
u = mannwhitneyu(d, a); x = T.dropna(subset=['km_to_nasutus']); rho = spearmanr(x.km_to_nasutus, x.nasutus_f4_ratio)
print(f'South der median {d.median():.3f} (n {len(d)}) vs South anc {a.median():.3f} (n {len(a)}): Mann-Whitney p = {u.pvalue:.3g}')
print(f'All South (n {len(x)}): Spearman rho ancestry vs km to nearest nasutus = {rho.statistic:.3f}, p = {rho.pvalue:.3g}')
print('significant (z > 3):', int((T.z > 3).sum()), 'of', len(T))
P = T.dropna(subset=['Lat']).groupby('PopID').agg(lat=('Lat', 'mean'), lon=('Long', 'mean'), n=('sample', 'size'), mean_f4=('nasutus_f4_ratio', 'mean'),
    km=('km_to_nasutus', 'mean'), group=('focal_group', lambda s: 'South der' if (s == 'south_der_node1194').any() else ('South anc' if (s == 'south_anc_node1145_noSCH').any() else 'other South'))).reset_index()
P.to_csv(f'{D}/results/s24_population_nasutus_ancestry.tsv', sep='\t', index=False)
