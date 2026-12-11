"""s25 (24 Nov 2026): nasutus introgression vs South sweeps under pre-declared looser tiers (user: current
criteria may be too strict). Introgression tiers: (I1) existing candidates (top 1% fdM + permutation BH); (I2) top 5% fdM among tested
windows. Sweep tiers (SNP-poor targets always removed): (S1) robust typed: P(h)+P(s) >= 0.9 and 3-fold type; (S2) P(h)+P(s) >= 0.9, any
type incl. ambiguous; (S3) P(h)+P(s) >= 0.7 (the project's selection-window definition), any type. Circular-shift enrichment (10,000
chromosome-wise shifts of the sweep labels). All tiers reported; not chosen to maximize overlap."""
import numpy as np, pandas as pd
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; OUT = f'{R}/species_level_introgression_20261113/results'
F = pd.read_csv(f'{OUT}/selected_window_fdM_fixed50kb.tsv.gz', sep='\t')
F = F[(F.P1 == 'gutC') & (F.P2 == 'gutS') & (F.P3 == 'nasutus') & F.tested.astype(bool)][['chrom', 'start0', 'f_dM', 'candidate']].copy()
F['I1'] = F.candidate.astype(bool); F['I2'] = F.f_dM >= F.f_dM.quantile(.95)
S = pd.read_csv(f'{R}/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv', sep='\t')
S = S[S.group.isin(['south_anc_node1145_noSCH', 'south_der_node1194']) & S.keep_primary].copy(); c = S.prob_hard + S.prob_soft
S['type'] = np.where(S.prob_hard >= 3 * S.prob_soft, 'hard', np.where(S.prob_soft >= 3 * S.prob_hard, 'soft', 'ambiguous'))
S['S1'] = (c >= .9) & (S.type != 'ambiguous'); S['S2'] = c >= .9; S['S3'] = c >= .7
rng = np.random.default_rng(7); NP = 10000; rows = []; hits = []
for g, s in S.groupby('group'):
    M = F.merge(s, on=['chrom', 'start0']).sort_values(['chrom', 'start0']).reset_index(drop=True)
    chroms = [np.flatnonzero(M.chrom.to_numpy() == ch) for ch in M.chrom.unique()]
    for it in ['I1', 'I2']:
        for st in ['S1', 'S2', 'S3']:
            a, b = M[it].to_numpy(), M[st].to_numpy(); obs = int((a & b).sum()); null = []
            for _ in range(NP):
                sh = np.empty_like(b)
                for idx in chroms: sh[idx] = np.roll(b[idx], int(rng.integers(len(idx))))
                null.append((a & sh).sum())
            null = np.array(null)
            rows.append(dict(group=g, introgression_tier=it, sweep_tier=st, windows=len(M), introgression_windows=int(a.sum()), sweep_windows=int(b.sum()),
                             overlap=obs, expected=round(float(null.mean()), 2), ratio=round(obs / null.mean(), 2) if null.mean() else np.nan, p=(int((null >= obs).sum()) + 1) / (NP + 1)))
            for _, r in M[a & b].iterrows(): hits.append(dict(group=g, introgression_tier=it, sweep_tier=st, chrom=r.chrom, start0=r.start0, f_dM=r.f_dM, P_sweep=r.prob_hard + r.prob_soft, type=r.type))
T = pd.DataFrame(rows); T.to_csv(f'{OUT}/s25_overlap_tiers.tsv', sep='\t', index=False); pd.DataFrame(hits).to_csv(f'{OUT}/s25_overlap_windows.tsv', sep='\t', index=False)
print(T.to_string(index=False))
