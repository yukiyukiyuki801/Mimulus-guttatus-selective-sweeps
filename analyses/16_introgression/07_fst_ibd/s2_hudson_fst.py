#!/usr/bin/env python
"""
Genome-wide pairwise Hudson FST (Bhatia et al. 2013, eq. 10; ratio of averages)
with a delete-one 1-Mb-block jackknife SE, for designs A and B.

Per-site filter, per pair: each group has >=50% of its chromosomes called and >=4
called alleles (pseudo-haploid: >=50% of individuals and >=4 called individuals).
Sites monomorphic in the pair contribute 0 to numerator and denominator, so
using informative-only VCF records is exact for the ratio of averages.
"""
import numpy as np, itertools, pandas as pd, sys
ROOT = "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ibd_fst_species_20261204"
BLOCK = 1_000_000
CHROMS = [f"Chr_{i:02d}" for i in range(1, 15)]

A = ["gutN", "gutC", "gutS", "nasutus", "laciniatus", "glaucescens", "corallinus",
     "southern_decorus", "northern_decorus", "tilingii", "caespitosa", "minor"]
SIX = ["north_anc", "north_der", "coast_anc", "coast_der", "south_anc", "south_der"]
B = SIX + A[3:]

def pair_sums(ac1, an1, ac2, an2, n1, n2, minfrac=0.5):
    ok = (an1 >= max(4, minfrac * n1)) & (an2 >= max(4, minfrac * n2))
    an1 = np.where(ok, an1, 2); an2 = np.where(ok, an2, 2)
    p1 = ac1 / an1; p2 = ac2 / an2
    num = (p1 - p2) ** 2 - p1 * (1 - p1) / (an1 - 1) - p2 * (1 - p2) / (an2 - 1)
    den = p1 * (1 - p2) + p2 * (1 - p1)
    return np.where(ok, num, 0.0), np.where(ok, den, 0.0), ok

def main():
    data = {}
    for c in CHROMS:
        z = np.load(f"{ROOT}/work/counts/{c}.npz")
        data[c] = {k: z[k] for k in z.files}
    groups = list(data[CHROMS[0]]["groups"])
    nind = dict(zip(groups, data[CHROMS[0]]["nind"]))
    labels = sorted(set(A) | set(SIX))
    pairs = list(itertools.combinations(labels, 2))
    rows = []
    for mode in ("diploid", "pseudohaploid"):
        acK, anK = ("AC", "AN") if mode == "diploid" else ("HAC", "HAN")
        for g1, g2 in pairs:
            i, j = groups.index(g1), groups.index(g2)
            n1 = nind[g1] * (2 if mode == "diploid" else 1); n2 = nind[g2] * (2 if mode == "diploid" else 1)
            bn, bd, bs = [], [], []
            for c in CHROMS:
                d = data[c]
                num, den, ok = pair_sums(d[acK][:, i].astype(float), d[anK][:, i].astype(float),
                                         d[acK][:, j].astype(float), d[anK][:, j].astype(float), n1, n2)
                blk = d["pos"] // BLOCK
                nb = blk.max() + 1
                bn.append(np.bincount(blk, num, nb)); bd.append(np.bincount(blk, den, nb)); bs.append(np.bincount(blk, ok, nb))
            bn = np.concatenate(bn); bd = np.concatenate(bd); bs = np.concatenate(bs)
            keep = bs > 0
            bn, bd, bs = bn[keep], bd[keep], bs[keep]
            fst = bn.sum() / bd.sum()
            loo = (bn.sum() - bn) / (bd.sum() - bd)
            B_ = len(loo)
            se = np.sqrt((B_ - 1) / B_ * np.sum((loo - loo.mean()) ** 2))
            rows.append(dict(mode=mode, pop1=g1, pop2=g2, n1_ind=nind[g1], n2_ind=nind[g2], hudson_fst=fst,
                             jackknife_se=se, blocks=B_, sites_used=int(bs.sum()),
                             mean_num=bn.sum() / bs.sum(), mean_den=bd.sum() / bs.sum()))
    df = pd.DataFrame(rows)
    df.to_csv(f"{ROOT}/results/fst_all_pairs.tsv", sep="\t", index=False)
    for name, labs in (("A_three_clades", A), ("B_six_groups", B)):
        sub = df[df.pop1.isin(labs) & df.pop2.isin(labs)].copy()
        sub.insert(0, "design", name)
        sub.to_csv(f"{ROOT}/results/fst_pairs_{name}.tsv", sep="\t", index=False)
        for mode in ("diploid", "pseudohaploid"):
            s = sub[sub["mode"] == mode]
            M = pd.DataFrame(np.nan, index=labs, columns=labs); S = M.copy()
            for _, r in s.iterrows():
                M.loc[r.pop1, r.pop2] = M.loc[r.pop2, r.pop1] = r.hudson_fst
                S.loc[r.pop1, r.pop2] = S.loc[r.pop2, r.pop1] = r.jackknife_se
            M.to_csv(f"{ROOT}/results/fst_matrix_{name}_{mode}.tsv", sep="\t")
            S.to_csv(f"{ROOT}/results/fst_se_matrix_{name}_{mode}.tsv", sep="\t")
    print(df[(df["mode"] == "diploid") & ((df.pop1 == "nasutus") | (df.pop2 == "nasutus"))].to_string())

if __name__ == "__main__":
    main()
