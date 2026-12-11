"""95% interval of the circular-shift null for the primary nasutus-introgression x sweep
overlap (top 5% fdM x P(H)+P(S) >= 0.9 any type, SNP-poor targets removed; tier I2 x S2), same procedure and seed as s25
(10,000 chromosome-wise shifts of the sweep labels). Writes results/s32_overlap_null_interval.tsv (for the paper figure)."""
import numpy as np, pandas as pd
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; OUT = f'{R}/species_level_introgression_20261113/results'
F = pd.read_csv(f'{OUT}/selected_window_fdM_fixed50kb.tsv.gz', sep='\t')
F = F[(F.P1 == 'gutC') & (F.P2 == 'gutS') & (F.P3 == 'nasutus') & F.tested.astype(bool)][['chrom', 'start0', 'f_dM']].copy(); F['I2'] = F.f_dM >= F.f_dM.quantile(.95)
S = pd.read_csv(f'{R}/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv', sep='\t')
S = S[S.group.isin(['south_anc_node1145_noSCH', 'south_der_node1194']) & S.keep_primary].copy(); S['S2'] = S.prob_hard + S.prob_soft >= .9
rng = np.random.default_rng(7); rows = []
for g, s in S.groupby('group'):
    M = F.merge(s, on=['chrom', 'start0']).sort_values(['chrom', 'start0']).reset_index(drop=True)
    chroms = [np.flatnonzero(M.chrom.to_numpy() == ch) for ch in M.chrom.unique()]; a, b = M.I2.to_numpy(), M.S2.to_numpy(); null = []
    for _ in range(10000):
        sh = np.empty_like(b)
        for idx in chroms: sh[idx] = np.roll(b[idx], int(rng.integers(len(idx))))
        null.append((a & sh).sum())
    null = np.array(null); obs = int((a & b).sum())
    rows.append(dict(group=g, overlap=obs, null_mean=null.mean(), null_lo95=np.quantile(null, .025), null_hi95=np.quantile(null, .975), p=((null >= obs).sum() + 1) / 10001))
T = pd.DataFrame(rows); T.to_csv(f'{OUT}/s32_overlap_null_interval.tsv', sep='\t', index=False); print(T)
