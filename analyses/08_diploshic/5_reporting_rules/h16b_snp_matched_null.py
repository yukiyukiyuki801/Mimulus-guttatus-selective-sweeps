"""H16b (24 Nov 2026): SNP-density-matched null for the six-group sharing in H16.
Windows shared by several groups have fewer SNPs (median 806 vs 1,248 for group-specific and 1,557 for unselected), so sharing could
reflect regions of low diversity in every group (low recombination, background selection) rather than parallel sweeps.
Null: within each group, the selected labels are permuted among windows of the same SNP-density decile (decile of the median
within-group SNP count across the six groups), 10,000 draws. This keeps each group's selected-window count per density decile.
It does not keep spatial clustering, so compare with the H16 circular-shift null. Same windows, tiers and sets as H16."""
import itertools, numpy as np, pandas as pd
W = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112'
exec(open(f'{W}/software/h16_six_group_overlap_current_rules.py').read().split("rng = np.random.default_rng")[0])
med = np.nanmedian(snp[G].to_numpy(), axis=1); dec = pd.qcut(med, 10, labels=False); bins = [np.flatnonzero(dec == d) for d in range(10)]
rng = np.random.default_rng(42); NP = 10000; rows = []
def mat(cut, kind):
    x = S.assign(sel=(S.c >= cut) & ((S.type == kind) if kind in ('hard', 'soft') else True))
    return x.pivot_table(index=['chrom', 'start0'], columns='group', values='sel', aggfunc='first').reindex(pd.MultiIndex.from_frame(grid))[G].fillna(False).astype(bool).to_numpy()
for cut in [0.9, 0.7]:
    for kind in ['any', 'hard', 'soft']:
        M = mat(cut, kind); O = M.T.astype(int) @ M.astype(int); k = np.bincount(M.sum(1), minlength=7)
        nk = np.zeros((NP, 7)); npair = np.zeros((NP, 6, 6))
        for b in range(NP):
            Mb = M.copy()
            for idx in bins:
                for j in range(6): Mb[idx, j] = M[rng.permutation(idx), j]
            nk[b] = np.bincount(Mb.sum(1), minlength=7); npair[b] = Mb.T.astype(int) @ Mb.astype(int)
        for q in [2, 3, 4]:
            o = k[q:].sum(); e = nk[:, q:].sum(1)
            rows.append(dict(cutoff=cut, set=kind, comparison=f'windows selected in >= {q} groups', observed=int(o), expected_matched=round(e.mean(), 2),
                             obs_over_exp=round(o / e.mean(), 2) if e.mean() else np.nan, p_excess=((e >= o).sum() + 1) / (NP + 1)))
        for i, j in itertools.combinations(range(6), 2):
            e = npair[:, i, j]
            rows.append(dict(cutoff=cut, set=kind, comparison=f'{lab[G[i]]} x {lab[G[j]]}', observed=int(O[i, j]), expected_matched=round(e.mean(), 2),
                             obs_over_exp=round(O[i, j] / e.mean(), 2) if e.mean() else np.nan, p_excess=((e >= O[i, j]).sum() + 1) / (NP + 1)))
T = pd.DataFrame(rows); T.to_csv(f'{W}/results/H16b_sharing_SNP_matched_null.tsv', sep='\t', index=False)
pd.set_option('display.width', 220); print(T[T.cutoff == .9].to_string(index=False))
