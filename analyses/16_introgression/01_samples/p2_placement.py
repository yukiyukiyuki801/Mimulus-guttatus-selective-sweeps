#!/usr/bin/env python3
"""Placement check for 35 untreed lab samples: genotype distance (mean |dosage difference|/2
over sites called in both) to every species-tree sample on the species-tree SNP set (7 previously dropped anomalies
excluded as references). Accept when the nearest reference has the nominal taxon and >=3 of the 5 nearest references
are the nominal taxon or its tree sister (laciniatus<->nasutus, northern<->southern decorus, caespitosa<->minor).
Possible duplicates: nearest distance < 0.25x the reference taxon's median nearest-neighbour distance."""
import glob, numpy as np, pandas as pd
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113'
NG = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/nonguttatus_overlap_introgression_20261112'
SIS = {'laciniatus': {'nasutus'}, 'nasutus': {'laciniatus'}, 'northern_decorus': {'southern_decorus'}, 'southern_decorus': {'northern_decorus'},
       'caespitosa': {'minor'}, 'minor': {'caespitosa'}}
G = None
for f in sorted(glob.glob(f'{R}/work/placement/Chr_*.gt.tsv.gz')):
    x = pd.read_csv(f, sep='\t', dtype=str); x.columns = [c.split(']')[-1].replace(':GT', '') for c in x.columns]
    G = x if G is None else pd.concat([G, x])
gt = G.iloc[:, 2:]
D = gt.apply(lambda c: c.str.replace('|', '/').map({'0/0': 0, '0/1': 1, '1/0': 1, '1/1': 2})).astype(float).values
names = list(gt.columns)
tree = pd.read_csv(f'{NG}/species_tree/samples.tsv', sep='\t').merge(pd.read_csv(f'{NG}/species_tree/tip_labels.tsv', sep='\t'), on='vcf_sample')
drop = set(pd.read_csv(f'{NG}/results/T2_dropped_samples.tsv', sep='\t').dropped_tip)
tree = tree[~tree.tip_label.isin(drop)]
tax = dict(zip(tree.vcf_sample, np.where(tree.taxon == 'guttatus', 'gut' + tree.group.str[0], tree.taxon)))
new = pd.read_csv(f'{R}/design/untreed_lab_candidates.tsv', sep='\t'); new = new[~new.in_hutchinson_by_id]
refs = [n for n in names if n in tax and tax[n] != 'glabratus_outgroup_Porch']
M = ~np.isnan(D); Z = np.nan_to_num(D)


def dist(a, B):
    m = M[:, [a]] & M[:, B]; return (np.abs(Z[:, [a]] - Z[:, B]) * m).sum(0) / 2 / m.sum(0)


ri = [names.index(r) for r in refs]; rt = np.array([tax[r] for r in refs])
nn_ref = np.array([np.sort(dist(i, ri))[1] for i in ri]); med = pd.Series(nn_ref).groupby(rt).median()
rows = []
for s, sp in zip(new['sample'], new.species):
    i = names.index(s); d = dist(i, ri); o = np.argsort(d)[:5]; near = rt[o]
    ok_set = {sp} | SIS.get(sp, set())
    rows.append(dict(sample=s, nominal_taxon=sp, n_called_sites=int(M[:, i].sum()), nearest_ref=refs[o[0]], nearest_taxon=near[0], nearest_dist=round(d[o[0]], 4),
                     five_nearest_taxa=','.join(near), taxon_median_nn_dist=round(med.get(sp, np.nan), 4),
                     accepted=(near[0] == sp) and sum(t in ok_set for t in near) >= 3,
                     possible_duplicate_of_ref=d[o[0]] < 0.25 * med.get(sp, np.inf)))
P = pd.DataFrame(rows); P.to_csv(f'{R}/results/untreed_lab_sample_placement.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 100); print(P.to_string(index=False))
