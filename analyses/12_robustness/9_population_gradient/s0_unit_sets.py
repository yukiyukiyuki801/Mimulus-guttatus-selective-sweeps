#!/usr/bin/env python3
"""step 0: unit sets for the 55 GEA populations (paper's single population definition:
population_diversity_662_corrected_4fold/merged50km_cladeaware_max20_min4; same IQ-TREE three-clade, sites within 50 km merged,
split above 20 plants, kept with >= 4 plants). Same draw scheme as the original s2_unit_features.py (new_pop units):
n8 / n6; one set if a population has exactly n plants, else 5 random n-subsets; 5 random same-n controls from all 662-cohort
members of the population's three-clade; rng seed 20261115. Change: units are the 55 populations with ALL their plants
(no restriction to the dominant 22-clade lineage, so membership equals the paper's population); the dominant lineage
is kept only as the label for the lineage random effect. Unit location = population centre from population_metadata.tsv."""
import json, numpy as np, pandas as pd
B = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4'
R = f'{B}/selection_scans/population_sweeps_pop55_20261208'
PD = f'{B}/population_diversity_662_corrected_4fold/merged50km_cladeaware_max20_min4'
meta = pd.read_csv(f'{R}/design/sample_metadata_662.tsv', sep='\t')
pm = pd.read_csv(f'{PD}.sample_metadata.tsv', sep='\t').merge(meta[['BAM', 'lineage_clade']], left_on='sample', right_on='BAM', validate='1:1')
assert len(pm) == 559 and (pm.iqtree_three_clade.notna()).all()
pops = pd.read_csv(f'{PD}.population_metadata.tsv', sep='\t')
rng = np.random.default_rng(20261115)
sets, units = [], []
for design, n in [('n8', 8), ('n6', 6)]:
    for u, d in pm.groupby('population'):
        lin = d.lineage_clade.value_counts().index[0]; c3 = d.iqtree_three_clade.value_counts().index[0]
        if design == 'n8': units.append(dict(unit=u, n_plants=len(d), clade3=c3, dominant_lineage=lin, n_dominant=int((d.lineage_clade == lin).sum()),
                                             n_lineages=d.lineage_clade.nunique()))
        if len(d) < n: continue
        subs = [d.BAM.values] if len(d) == n else [rng.choice(d.BAM.values, n, replace=False) for _ in range(5)]
        for i, s in enumerate(subs): sets.append(dict(set_id=f'{design}_{u}_s{i}', design=design, kind='unit', unit=u, clade3=c3, lineage=lin, samples=list(s)))
        pool = meta[meta.iqtree_three_clade == c3].BAM.values
        for i in range(5): sets.append(dict(set_id=f'{design}_{u}_ctrl{i}', design=design, kind='control', unit=u, clade3=c3, lineage=lin,
                                            samples=list(rng.choice(pool, n, replace=False))))
json.dump(sets, open(f'{R}/design/unit_sets.json', 'w'))
U = pd.DataFrame(units).merge(pops[['population', 'latitude', 'longitude']], left_on='unit', right_on='population').drop(columns='population')
U['qualifies_n8'] = U.n_plants >= 8; U['qualifies_n6'] = U.n_plants >= 6
U.to_csv(f'{R}/design/units_pop55.tsv', sep='\t', index=False)
print(len(sets), 'sets'); print(U.groupby('clade3')[['qualifies_n8', 'qualifies_n6']].sum(), U[['qualifies_n8', 'qualifies_n6']].sum())
