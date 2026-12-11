#!/usr/bin/env python3
"""step 4: per-population summary. For each unit (and its 5 same-clade random controls), each classifier and
design: fraction of windows called hard / soft (and linked classes), hard share H/(H+S), mean G12 / G2G1 in central targets, averaged
over the unit's subsets. Distance from the clade core = great-circle km from the mean coordinate of the clade's ANCESTRAL focal group
(as in B2). Spearman correlations of unit-minus-control hard share with distance, per clade x classifier."""
import glob, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208'
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
P = pd.concat(pd.read_csv(f, sep='\t', dtype={'unit': str}) for f in sorted(glob.glob(f'{R}/work/pred_Chr_*.tsv.gz')))
meta = pd.read_csv(f'{R}/design/sample_metadata_662.tsv', sep='\t')
pm = pd.read_csv(f'{SS}/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv', sep='\t', header=None, names=['BAM', 'g'])
anc = {'northern': 'north_anc_node672', 'coastal': 'coast_anc_node997', 'southern': 'south_anc_node1145_noSCH'}
def hav(a, b, c, d):
    r = np.pi / 180; q = np.sin((c - a) * r / 2) ** 2 + np.cos(a * r) * np.cos(c * r) * np.sin((d - b) * r / 2) ** 2; return 12742 * np.arcsin(np.sqrt(q))
core = {c: meta[meta.BAM.isin(pm[pm.g == g].BAM)][['Lat', 'Long']].mean() for c, g in anc.items()}
sets = {s['set_id']: s for s in json.load(open(f'{R}/design/unit_sets.json'))}
# pop55: unit location = population centre from the population metadata (design/units_pop55.tsv)
loc = pd.read_csv(f'{R}/design/units_pop55.tsv', sep='\t').set_index('unit')[['latitude', 'longitude']].rename(columns={'latitude': 'Lat', 'longitude': 'Long'})
f = P.groupby(['set_id', 'design', 'kind', 'unit', 'clade3', 'lineage', 'classifier']).agg(
    n_windows=('call', 'size'), hard=('call', lambda c: (c == 'hard').mean()), soft=('call', lambda c: (c == 'soft').mean()),
    linkedHard=('call', lambda c: (c == 'linkedHard').mean()), linkedSoft=('call', lambda c: (c == 'linkedSoft').mean()),
    neutral=('call', lambda c: (c == 'neutral').mean()), G12=('G12', 'mean'), G2G1=('G2G1', 'mean')).reset_index()
f['hard_share'] = f.hard / (f.hard + f.soft)
f['classifier_role'] = np.where(f.classifier.str.contains('_anc_'), 'anc_classifier', 'der_classifier')
f.to_csv(f'{R}/results/set_level_call_fractions.tsv', sep='\t', index=False)
cols = ['hard', 'soft', 'linkedHard', 'linkedSoft', 'neutral', 'hard_share', 'G12', 'G2G1']
u = f.groupby(['design', 'kind', 'unit', 'clade3', 'lineage', 'classifier_role'])[cols].mean().reset_index()
U = u[u.kind == 'unit'].merge(u[u.kind == 'control'], on=['design', 'unit', 'clade3', 'lineage', 'classifier_role'], suffixes=('', '_ctrl'))
for c in cols: U[f'{c}_minus_ctrl'] = U[c] - U[f'{c}_ctrl']
U['lat'] = U.unit.map(loc.Lat); U['lon'] = U.unit.map(loc.Long)
U['km_from_core'] = [hav(core[c].Lat, core[c].Long, a, b) for c, a, b in zip(U.clade3, U.lat, U.lon)]
U['n_samples'] = [sum(m == x['lineage'] for m in [x['lineage']]) for x in [{'lineage': l} for l in U.lineage]]
U.drop(columns=['kind', 'kind_ctrl', 'n_samples'], errors='ignore').to_csv(f'{R}/results/unit_vs_control_summary.tsv', sep='\t', index=False)
rows = []
for (d, c, r), g in U.groupby(['design', 'clade3', 'classifier_role']):
    for y in ['hard_share', 'hard_share_minus_ctrl', 'soft', 'hard']:
        ok = g[y].notna()
        rho, p = spearmanr(g.km_from_core[ok], g[y][ok]) if ok.sum() >= 4 else (np.nan, np.nan)
        rows.append(dict(design=d, clade3=c, classifier_role=r, metric=y, n_units=int(ok.sum()), spearman_rho=rho, p=p))
pd.DataFrame(rows).to_csv(f'{R}/results/distance_correlations.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
print(U[U.design == 'n8'][['clade3', 'unit', 'lineage', 'classifier_role', 'km_from_core', 'hard', 'soft', 'hard_share', 'hard_share_ctrl', 'G12']].sort_values(['clade3', 'classifier_role', 'km_from_core']).round(3).to_string(index=False))
print(pd.DataFrame(rows).round(3).to_string(index=False))
