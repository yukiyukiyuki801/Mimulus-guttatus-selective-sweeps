#!/usr/bin/env python3
"""Write bcftools +fill-tags population files: each sample -> taxon plus a fixed random half
(taxon_h1 / taxon_h2; seed 20261113) used for the Dsuite-style f4-ratio, which splits P3 into two subsets."""
import numpy as np, pandas as pd
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113'
T = pd.read_csv(f'{R}/design/samples.tsv', sep='\t'); rng = np.random.default_rng(20261113)
T['half'] = ''
for t, ix in T.groupby('taxon').groups.items():
    o = rng.permutation(len(ix)); h = np.where(o < (len(ix) + 1) // 2, 'h1', 'h2'); T.loc[ix, 'half'] = [f'{t}_{x}' for x in h]
T.to_csv(f'{R}/design/samples_with_halves.tsv', sep='\t', index=False)
for d, g in T.groupby('dataset'):
    out = g.groupby('sample').apply(lambda x: ','.join(list(x.taxon) + list(x.half)), include_groups=False)
    # bcftools +fill-tags -S rejects two-letter sample names (BR, LL, DL); s3 streams names prefixed with S_ via reheader
    out.index = 'S_' + out.index; out.to_csv(f'{R}/design/{d}.popfile.tsv', sep='\t', header=False)
    g2 = g[['sample']].drop_duplicates(); g2.assign(new='S_' + g2['sample']).to_csv(f'{R}/design/{d}.rename.tsv', sep='\t', header=False, index=False)
    groups = sorted(set(g.taxon) | set(g.half)); open(f'{R}/design/{d}.groups.txt', 'w').write('\n'.join(groups) + '\n')
    print(d, len(out), groups)
