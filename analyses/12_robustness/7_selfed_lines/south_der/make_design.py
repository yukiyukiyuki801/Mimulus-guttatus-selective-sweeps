#!/usr/bin/env python3
"""freeze subsets
(full, noG2plus, 20 random draws of the no-G2+ size from the full group; seed 20261204)."""
import csv, json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; B = ROOT.parents[1]
GROUP = 'south_der_node1194'
names = json.loads((B/'selection_scans/diploshic_literature_priors_20261030/groups'/GROUP/'design/group_profile.json').read_text())['sample_names']
ct = {r['BAM']: r for r in csv.DictReader(open(B/'selection_scans/sample_crosstype_audit_20261203/results/six_group_sample_crosstype.tsv'), delimiter='\t') if r['group'] == GROUP}
assert set(ct) == set(names); N = len(names)
G2PLUS = {'G2', 'G3', 'G4', 'G5', 'G6', 'G7', 'Inbred', 'Selfed G2+ (old lab line)'}
keep = [i for i, n in enumerate(names) if ct[n]['cross_type'] not in G2PLUS]
drop = [i for i, n in enumerate(names) if ct[n]['cross_type'] in G2PLUS]
K = len(keep); assert K + len(drop) == N and len(drop) > 0
rng = np.random.default_rng(20261204)
subsets = {'full': list(range(N)), 'noG2plus': keep}
for r in range(20):
    subsets[f'draw{r:02d}'] = sorted(int(x) for x in rng.choice(N, K, replace=False))
samples = [dict(index=i, BAM=n, code=ct[n]['code'], cross_type=ct[n]['cross_type'], in_noG2plus=i in keep,
                n_draws_including=sum(i in subsets[f'draw{r:02d}'] for r in range(20))) for i, n in enumerate(names)]
d = dict(group=GROUP, sample_order=names, G2plus_cross_types=sorted(G2PLUS), seed=20261204,
         draws_fixed_across_chromosomes=True, subsets=subsets,
         excluded=[dict(BAM=names[i], code=ct[names[i]]['code'], cross_type=ct[names[i]]['cross_type']) for i in drop],
         draw_overlap_with_noG2plus=[len(set(subsets[f'draw{r:02d}']) & set(keep)) for r in range(20)])
(ROOT/'design/subsets.json').write_text(json.dumps(d, indent=1) + '\n')
with open(ROOT/'results/samples.tsv', 'w') as f:
    w = csv.DictWriter(f, fieldnames=list(samples[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(samples)
print(d['excluded']); print(d['draw_overlap_with_noG2plus'])
