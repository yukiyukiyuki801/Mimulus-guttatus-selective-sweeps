"""re-plot of the existing six-group PopLDdecay results (SNPable-filtered; run
ld_decay_six_focal_poplddecay_snpable_filtered) with decay-percentage points. No LD is recomputed.
Input: per-chromosome PopLDdecay mean r2 per distance (six_focal_poplddecay_by_chr.tsv). Per group: mean r2 across the 14 chromosomes
in 500-bp distance bins to 300 kb. Decay is measured from the first bin (r2_0, 0-500 bp) to the background level (r2_bg, mean of
240-300 kb, as in the earlier H12/G12 audit): decay(d) = (r2_0 - r2(d)) / (r2_0 - r2_bg). Distances at which 50% and 90% decay is
first reached are linearly interpolated between bins. These are descriptive summaries, not recombination estimates."""
import numpy as np, pandas as pd
S = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ld_decay_six_focal_poplddecay_snpable_filtered/summary/six_focal_poplddecay_by_chr.tsv'
D = pd.read_csv(S, sep='\t', dtype={'group_id': 'category', 'chromosome': 'category', 'distance_bp': np.int32, 'r2': np.float32})
D = D[D.distance_bp <= 300000]; D['bin'] = (D.distance_bp - 1) // 500
B = D.groupby(['group_id', 'chromosome', 'bin'], observed=True).r2.mean().groupby(['group_id', 'bin'], observed=True).mean().reset_index()
B['distance_kb'] = (B['bin'] * 500 + 250) / 1000
B.to_csv('results/LD_decay_500bp_bins.tsv', sep='\t', index=False)
rows = []
for g, x in B.groupby('group_id', observed=True):
    x = x.sort_values('distance_kb'); r0 = x.r2.iloc[0]; bg = x[(x.distance_kb >= 240)].r2.mean()
    dec = (r0 - x.r2.to_numpy()) / (r0 - bg); d = x.distance_kb.to_numpy(); r = x.r2.to_numpy()
    o = dict(group=g, r2_initial_0_500bp=r0, r2_background_240_300kb=bg)
    for p in [0.5, 0.7, 0.9]:
        i = int(np.argmax(dec >= p)); o[f'decay{int(p*100)}_kb'] = d[0] if i == 0 else d[i-1] + (p - dec[i-1]) / (dec[i] - dec[i-1]) * (d[i] - d[i-1])
        o[f'decay{int(p*100)}_r2'] = r0 - p * (r0 - bg)
    rows.append(o)
T = pd.DataFrame(rows); T.to_csv('results/LD_decay_distances.tsv', sep='\t', index=False); print(T.round(4).to_string(index=False))
