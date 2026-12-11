"""H16 (24 Nov 2026): diPloSHIC sweep-window overlap among the six groups under the CURRENT reporting rules,
and a test for excess sharing (parallel adaptation signal).
Windows: current 50-kb diPloSHIC targets (H6 table); universe = targets passing the SNP-poor filter (keep_primary: >= 200 within-group
segregating SNPs and >= 30% callable) in ALL six groups. Selected = P(hard)+P(soft) >= 0.9 (primary; 0.7 sensitivity). Sets:
any (combined support, any type incl. ambiguous), hard (P(h) >= 3 P(s)), soft (P(s) >= 3 P(h)).
Outputs: exact six-group membership patterns; pairwise overlap, Jaccard and observed/expected; number of groups sharing each window vs
null. Null: each group's labels circularly shifted independently within each chromosome along the sorted common grid (10,000 draws;
preserves each group's count and clustering of selected windows per chromosome, breaks cross-group alignment).
Pair classes: within-clade (anc vs der of the same clade; share recent ancestry), between-clade same stage (anc-anc or der-der) and
between-clade mixed. Shared windows are also compared for SNP density (shared low-diversity regions could reflect linked selection or
low recombination rather than parallel sweeps). Overlap of windows does not show that the same allele or mutation was selected."""
import itertools, numpy as np, pandas as pd
W = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112'
S = pd.read_csv(f'{W}/results/H6_targets_with_SNP_counts.tsv', sep='\t')
G = ['north_anc_node672', 'north_der_node968', 'south_anc_node1145_noSCH', 'south_der_node1194', 'coast_anc_node997', 'coast_der_node1057']
lab = {g: g.split('_')[0].capitalize() + ' ' + g.split('_')[1] for g in G}
clade = {g: g.split('_')[0] for g in G}; stage = {g: g.split('_')[1] for g in G}
keep = S.pivot_table(index=['chrom', 'start0'], columns='group', values='keep_primary', aggfunc='first').fillna(False).astype(bool)
U = keep[keep[G].all(1)].index
S = S.set_index(['chrom', 'start0']).loc[lambda d: d.index.isin(U)].reset_index()
S['c'] = S.prob_hard + S.prob_soft
S['type'] = np.where(S.prob_hard >= 3 * S.prob_soft, 'hard', np.where(S.prob_soft >= 3 * S.prob_hard, 'soft', 'ambiguous'))
grid = S[['chrom', 'start0']].drop_duplicates().sort_values(['chrom', 'start0']).reset_index(drop=True)
chroms = [np.flatnonzero(grid.chrom.to_numpy() == ch) for ch in grid.chrom.unique()]
snp = S.pivot_table(index=['chrom', 'start0'], columns='group', values='S').reindex(pd.MultiIndex.from_frame(grid))
rng = np.random.default_rng(20261124); NP = 10000
pat_rows, pair_rows, share_rows, snp_rows, typ_rows = [], [], [], [], []
def mat(cut, kind):
    x = S.assign(sel=(S.c >= cut) & ((S.type == kind) if kind in ('hard', 'soft') else True))
    m = x.pivot_table(index=['chrom', 'start0'], columns='group', values='sel', aggfunc='first').reindex(pd.MultiIndex.from_frame(grid))[G]
    return m.fillna(False).astype(bool).to_numpy()
for cut in [0.9, 0.7]:
    for kind in ['any', 'hard', 'soft']:
        M = mat(cut, kind); n = M.sum(0)
        # exact patterns
        pats = pd.Series([''.join('1' if v else '0' for v in r) for r in M]).value_counts()
        for p, c in pats.items():
            if p == '000000': continue
            pat_rows.append(dict(cutoff=cut, set=kind, pattern=p, groups='+'.join(lab[G[i]] for i in range(6) if p[i] == '1'), n_groups=p.count('1'), windows=int(c)))
        # null
        null_pairs = np.zeros((NP, 6, 6)); null_k = np.zeros((NP, 7))
        for b in range(NP):
            Mb = np.empty_like(M)
            for j in range(6):
                for idx in chroms: Mb[idx, j] = np.roll(M[idx, j], int(rng.integers(len(idx))))
            null_pairs[b] = Mb.T.astype(int) @ Mb.astype(int); null_k[b] = np.bincount(Mb.sum(1), minlength=7)
        O = M.T.astype(int) @ M.astype(int)
        for i, j in itertools.combinations(range(6), 2):
            gi, gj = G[i], G[j]; e = null_pairs[:, i, j]
            cls = 'within-clade' if clade[gi] == clade[gj] else ('between-clade, same stage' if stage[gi] == stage[gj] else 'between-clade, mixed stage')
            pair_rows.append(dict(cutoff=cut, set=kind, group1=lab[gi], group2=lab[gj], pair_class=cls, n1=int(n[i]), n2=int(n[j]), shared=int(O[i, j]),
                                  jaccard=round(O[i, j] / (n[i] + n[j] - O[i, j]), 4) if n[i] + n[j] else np.nan, expected=round(e.mean(), 2),
                                  obs_over_exp=round(O[i, j] / e.mean(), 2) if e.mean() else np.nan, p_excess=((e >= O[i, j]).sum() + 1) / (NP + 1)))
        k = np.bincount(M.sum(1), minlength=7)
        for q in range(1, 7):
            obs_ge = k[q:].sum(); null_ge = null_k[:, q:].sum(1)
            share_rows.append(dict(cutoff=cut, set=kind, shared_by_at_least=q, observed=int(obs_ge), expected=round(null_ge.mean(), 2),
                                   obs_over_exp=round(obs_ge / null_ge.mean(), 2) if null_ge.mean() else np.nan, p_excess=((null_ge >= obs_ge).sum() + 1) / (NP + 1)))
        # between-clade sharing (window selected in >= 2 clades) vs null
        cl = np.array([[M[:, [G.index(g) for g in G if clade[g] == c]].any(1) for c in ['north', 'south', 'coast']]]).squeeze().T
        obs_bc = int((cl.sum(1) >= 2).sum())
        share_rows.append(dict(cutoff=cut, set=kind, shared_by_at_least='>=2 clades', observed=obs_bc, expected=np.nan, obs_over_exp=np.nan, p_excess=np.nan))
        # SNP density: windows selected in >= 3 groups vs selected in exactly 1 (each group's own SNP count, median across groups)
        nsel = M.sum(1); med = np.nanmedian(snp[G].to_numpy(), axis=1)
        for lbl, msk in [('selected in 1 group', nsel == 1), ('selected in 2 groups', nsel == 2), ('selected in >=3 groups', nsel >= 3), ('not selected', nsel == 0)]:
            snp_rows.append(dict(cutoff=cut, set=kind, class_=lbl, windows=int(msk.sum()), median_SNPs_across_groups=float(np.median(med[msk])) if msk.any() else np.nan))
# type concordance at windows selected (any type, >=0.9) in >= 2 groups
x = S[S.c >= .9].groupby(['chrom', 'start0']).filter(lambda d: len(d) >= 2)
for (ch, s0), d in x.groupby(['chrom', 'start0']):
    typ_rows.append(dict(chrom=ch, start0=s0, n_groups=len(d), groups='+'.join(lab[g] for g in d.group), types='+'.join(d.type),
                         clades=len(set(clade[g] for g in d.group)), mixed_hard_soft=('hard' in set(d.type)) and ('soft' in set(d.type))))
R = f'{W}/results/H16_'
pd.DataFrame(pat_rows).sort_values(['cutoff', 'set', 'windows'], ascending=[False, True, False]).to_csv(R + 'six_group_patterns.tsv', sep='\t', index=False)
P = pd.DataFrame(pair_rows); P.to_csv(R + 'pairwise_overlap.tsv', sep='\t', index=False)
K = pd.DataFrame(share_rows); K.to_csv(R + 'sharing_vs_null.tsv', sep='\t', index=False)
pd.DataFrame(snp_rows).to_csv(R + 'shared_window_SNP_density.tsv', sep='\t', index=False)
T = pd.DataFrame(typ_rows); T.to_csv(R + 'shared_window_types.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
print('universe', len(grid))
print(P[P.cutoff == .9].to_string(index=False)); print(K[K.cutoff == .9].to_string(index=False))
print(pd.DataFrame(snp_rows).query('cutoff==0.9').to_string(index=False))
print(T.groupby(['clades', 'mixed_hard_soft']).size())
