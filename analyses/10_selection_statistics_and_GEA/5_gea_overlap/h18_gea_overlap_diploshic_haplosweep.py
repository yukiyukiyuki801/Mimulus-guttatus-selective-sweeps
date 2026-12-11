"""H18 (2 Dec 2026): GEA x sweep enrichment for diPloSHIC and HaploSweep separately and for their union.
Same design as H15 (software/h15_gea_sweep_current_rules.py): universe = current 50-kb targets passing the SNP-poor filter (H6
keep_primary) that have GEA data; GEA outlier = either 25-kb bin in the author-WZA empirical top 1% for any of PC1-3;
null = chromosome-wise circular shift of the sweep labels over the sorted target grid (10,000); ratio = observed / mean null.
Sweep sets:
  diPloSHIC  = P(hard)+P(soft) >= 0.9 (current rule)
  HaploSweep = WZA top 1% (primary) or top 5% of P(iHSL)-based WZA (haplosweep_empirical_typing_20261126/results/windows_*.tsv)
  union      = diPloSHIC OR HaploSweep;  both = diPloSHIC AND HaploSweep
Output: results/H18_GEA_overlap_diploshic_haplosweep.tsv"""
import numpy as np, pandas as pd, glob
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; W = f'{SS}/hardsoft_colonization_hypotheses_20261112'
S = pd.read_csv(f'{W}/results/H6_targets_with_SNP_counts.tsv', sep='\t'); S = S[S.keep_primary]
G = pd.read_csv(f'{SS}/window_stats_25kb_callable30_20261108/results/GEA_author_WZA_25kb.tsv.gz', sep='\t')
G = G[G.master_pass30.astype(str) == 'True']; G['t0'] = (G.start0 // 50000) * 50000
gea = G.groupby(['chrom', 't0']).empirical_top1pct.apply(lambda x: (x.astype(str) == 'True').any()).rename('gea_top1').reset_index().rename(columns={'t0': 'start0'})
H = pd.concat([pd.read_csv(f, sep='\t', usecols=['group', 'chrom', 'start0', 'WZA_p']) for f in glob.glob(f'{SS}/haplosweep_empirical_typing_20261126/results/windows_*.tsv')])
rng = np.random.default_rng(20261202); NP = 10000; rows = []
for g, s in S.groupby('group'):
    M = s.merge(gea, on=['chrom', 'start0']).merge(H[H.group == g].drop(columns='group'), on=['chrom', 'start0'], how='left')
    M = M.sort_values(['chrom', 'start0']).reset_index(drop=True)
    d = ((M.prob_hard + M.prob_soft) >= .9).to_numpy()
    sets = {}
    for q, lab in [(.01, 'top1'), (.05, 'top5')]:
        h = (M.WZA_p <= q).fillna(False).to_numpy()
        sets[f'HaploSweep_{lab}'] = h; sets[f'union_{lab}'] = d | h; sets[f'both_{lab}'] = d & h
    sets = {'diPloSHIC': d, **sets}
    a = M.gea_top1.to_numpy(); chroms = [np.flatnonzero(M.chrom.to_numpy() == ch) for ch in M.chrom.unique()]
    shifts = [rng.integers(len(idx), size=NP) for idx in chroms]   # same shifts for every set within a group
    for t, b in sets.items():
        null = np.zeros(NP)
        for idx, sh in zip(chroms, shifts):
            bb, aa = b[idx], a[idx]
            null += np.array([(aa & np.roll(bb, k)).sum() for k in sh])
        obs = int((a & b).sum())
        rows.append(dict(group=g, sweep_set=t, windows=len(M), gea_windows=int(a.sum()), sweep_windows=int(b.sum()), overlap=obs,
                         expected=round(null.mean(), 2), ratio=round(obs / null.mean(), 2) if null.mean() else np.nan,
                         frac_sweeps_GEA=round(obs / b.sum(), 3) if b.sum() else np.nan, frac_other_GEA=round(a[~b].mean(), 3),
                         p_enrichment=(int((null >= obs).sum()) + 1) / (NP + 1)))
T = pd.DataFrame(rows); T.to_csv(f'{W}/results/H18_GEA_overlap_diploshic_haplosweep.tsv', sep='\t', index=False)
pd.set_option('display.width', 220); print(T.to_string(index=False))
