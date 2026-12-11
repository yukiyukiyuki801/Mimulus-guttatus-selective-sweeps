#!/usr/bin/env python3
"""Genome-wide gate deciding which donor->guttatus trios get window tests (native Dsuite results).
Pass requires all of:
  (1) DtriosCombine tree-oriented trio has P2 = recipient guttatus clade and P3 = donor (Dsuite swaps P1/P2 so D>=0;
      a swap means the excess sharing is with P1, not the recipient), D > 0.02 (>2x batch-control maximum 0.009)
      and Bonferroni p < 0.05 over 220 trios;
  (2) f-branch (Dsuite Fbranch, p threshold = Bonferroni 0.05/220) > 0 for the recipient's own branch with that donor,
      or for its ancestral branch anc(gutC,gutS) when the recipient is gutC/gutS (sharing inherited from that ancestor).
Window statistics for trios that fail are kept in the tables but never called candidates."""
import numpy as np, pandas as pd
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113'
O = f'{R}/dsuite/out/main'
T = pd.read_csv(f'{O}/main_genome_combined_tree.txt', sep='\t')
T['p_bonferroni'] = np.minimum(T['p-value'] * len(T), 1)
fb = pd.read_csv(f'{O}/fbranch_p0.000227.txt', sep='\t', nrows=22).set_index('branch_descendants').drop(columns='branch')
fb01 = pd.read_csv(f'{O}/fbranch_p0.01.txt', sep='\t', nrows=22).set_index('branch_descendants').drop(columns='branch')
trios = pd.read_csv(f'{R}/dsuite/sets/dinvestigate_window_sizes.tsv', sep='\t')
rows = []
for r in trios.itertuples():
    m = T[(T.P3 == r.P3) & (((T.P1 == r.P1) & (T.P2 == r.P2)) | ((T.P1 == r.P2) & (T.P2 == r.P1)))].iloc[0]
    oriented = m.P2 == r.P2
    fb_own = float(fb.loc[r.P2, r.P3]); fb_anc = float(fb.loc['gutC,gutS', r.P3]) if r.P2 in ('gutC', 'gutS') else np.nan
    g1 = oriented and m.Dstatistic > 0.02 and m.p_bonferroni < 0.05
    g2 = (fb_own > 0) or (r.P2 in ('gutC', 'gutS') and fb_anc > 0)
    rows.append(dict(P1=r.P1, P2_recipient=r.P2, P3_donor=r.P3, dsuite_P1=m.P1, dsuite_P2=m.P2, D=m.Dstatistic, Z=m['Z-score'], p_bonferroni=m.p_bonferroni,
                     f4_ratio=m['f4-ratio'], excess_with_recipient=oriented, fb_recipient_bonf=fb_own, fb_recipient_p01=float(fb01.loc[r.P2, r.P3]),
                     fb_anc_CS_bonf=fb_anc, gate_D=g1, gate_fbranch=g2, pass_gate=g1 and g2))
G = pd.DataFrame(rows).drop_duplicates(['P2_recipient', 'P3_donor', 'P1'])
G.to_csv(f'{R}/results/genomewide_gate.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print(G.round(4).to_string(index=False))
