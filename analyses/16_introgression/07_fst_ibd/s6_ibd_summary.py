#!/usr/bin/env python
"""
Summarise IBD segments (IBDseq primary; hap-IBD sensitivity) by individual pair, group pair and
length class, for design A (3 guttatus clades + taxa) and design B (6 focal groups + other guttatus
+ taxa). Usage: s6_ibd_summary.py ibdseq|hapibd

hap-IBD reports haplotype-pair segments; they are merged into individual-pair IBD coverage
(union of intervals over the 4 haplotype pairs) so that each caller gives individual-pair segments.
Physical length in Mb is primary; cM-equivalent uses the project working constant 4 cM/Mb.
"""
import sys, gzip, numpy as np, pandas as pd, itertools
ROOT = "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ibd_fst_species_20261204"
SP = "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113"
META = "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_existing_classifiers_20261114/design/sample_metadata_662.tsv"
caller = sys.argv[1]
CHROMS = [f"Chr_{i:02d}" for i in range(1, 15)]
CM_PER_MB = 4.0
EDGES = [0, 0.25, 0.5, 1.25, np.inf]               # Mb; = 1, 2, 5 cM-equivalent
CLASSES = ["lt0.25Mb(<1cMeq)", "0.25-0.5Mb(1-2cMeq)", "0.5-1.25Mb(2-5cMeq)", "ge1.25Mb(>5cMeq)"]
THRESH = {"all": 0, "gt1cMeq": 0.25, "gt2cMeq": 0.5, "gt5cMeq": 1.25}

def sets(p):
    return dict(l.rstrip("\n").split("\t")[:2] for l in open(p))
A = {s: g for s, g in sets(f"{SP}/dsuite/sets/main_SETS.txt").items() if g not in ("xxx", "Outgroup")}
six = {s: g for s, g in sets(f"{SP}/dsuite/sets/six_SETS.txt").items() if g not in ("xxx", "Outgroup")}
Bl = {}
for s, g in A.items():
    if s in six and g.startswith("gut") is False:
        Bl[s] = g
    elif s in six:
        Bl[s] = six[s]
    else:
        Bl[s] = "other_" + g        # non-focal guttatus of that clade
samples = sorted(A)

def read_segments():
    out = []
    for c in CHROMS:
        f = f"{ROOT}/work/{caller}/{c}.ibd.gz"
        d = pd.read_csv(f, sep="\t", header=None, compression="gzip",
                        usecols=[0, 2, 4, 5, 6], names=["id1", "id2", "chrom", "start", "end"])
        a = np.where(d.id1.values < d.id2.values, d.id1.values, d.id2.values)
        b = np.where(d.id1.values < d.id2.values, d.id2.values, d.id1.values)
        d["id1"], d["id2"] = a, b
        if caller.startswith("hapibd"):   # union of haplotype-pair intervals per individual pair
            d = d.sort_values(["id1", "id2", "start"])
            merged = []
            for (i1, i2), g in d.groupby(["id1", "id2"], sort=False):
                s, e = g.start.values, g.end.values
                cs, ce = s[0], e[0]
                for x, y in zip(s[1:], e[1:]):
                    if x <= ce:
                        ce = max(ce, y)
                    else:
                        merged.append((i1, i2, c, cs, ce)); cs, ce = x, y
                merged.append((i1, i2, c, cs, ce))
            d = pd.DataFrame(merged, columns=["id1", "id2", "chrom", "start", "end"])
        out.append(d)
        print(c, len(d), flush=True)
    d = pd.concat(out, ignore_index=True)
    d["raw_len_mb"] = (d.end - d.start + 1) / 1e6
    # Length = ACCESSIBLE length: overlap of the segment with marker-dense runs (100-kb bins with
    # >=1000 informative sites; design/accessible_100kb_runs.bed). About half the genome (masked /
    # heterochromatic) has almost no markers; IBD calls spanning those deserts otherwise get spurious
    # physical lengths. Segments with no accessible overlap are dropped.
    acc = pd.read_csv(f"{ROOT}/design/accessible_100kb_runs.bed", sep="\t", names=["chrom", "s", "e"])
    d["len_mb"] = 0.0
    for _, r in acc.iterrows():
        m = ((d.chrom == r.chrom) & (d.start < r.e) & (d.end > r.s)).values
        d.loc[m, "len_mb"] += (np.minimum(d.end.values[m] + 1, r.e) - np.maximum(d.start.values[m], r.s)) / 1e6
    d = d[d.len_mb > 0].reset_index(drop=True)
    d["cls"] = pd.cut(d.len_mb, EDGES, right=False, labels=CLASSES)
    return d

seg = read_segments()
seg = seg[seg.id1.isin(A) & seg.id2.isin(A)]
seg.groupby("cls", observed=False).size().to_csv(f"{ROOT}/results/ibd_{caller}_segment_class_counts.tsv", sep="\t")
# individual-pair table
rows = []
agg = {}
for t, thr in THRESH.items():
    s = seg[seg.len_mb >= thr] if thr > 0 else seg
    g = s.groupby(["id1", "id2"]).len_mb.agg(["size", "sum", "max"])
    g.columns = [f"n_{t}", f"Mb_{t}", f"maxMb_{t}"] if t == "all" else [f"n_{t}", f"Mb_{t}", f"max_{t}"]
    agg[t] = g
pairtab = pd.concat(agg.values(), axis=1).fillna(0).reset_index()
pairtab = pairtab.drop(columns=[c for c in pairtab.columns if c.startswith("max_")])
pairtab["A1"], pairtab["A2"] = pairtab.id1.map(A), pairtab.id2.map(A)
pairtab["B1"], pairtab["B2"] = pairtab.id1.map(Bl), pairtab.id2.map(Bl)
pairtab.to_csv(f"{ROOT}/results/ibd_{caller}_individual_pairs.tsv.gz", sep="\t", index=False, compression="gzip")

def group_summary(lab, design):
    cnt = pd.Series(lab).value_counts()
    gs = sorted(cnt.index)
    p = pairtab.copy()
    g1 = p.id1.map(lab); g2 = p.id2.map(lab)
    p["ga"] = np.where(g1 <= g2, g1, g2); p["gb"] = np.where(g1 <= g2, g2, g1)
    res = []
    for a, b in itertools.combinations_with_replacement(gs, 2):
        npairs = cnt[a] * cnt[b] if a != b else cnt[a] * (cnt[a] - 1) // 2
        if npairs == 0:
            continue
        q = p[(p.ga == a) & (p.gb == b)]
        r = dict(design=design, group1=a, group2=b, n1=cnt[a], n2=cnt[b], n_individual_pairs=npairs)
        for t in THRESH:
            r[f"segments_per_pair_{t}"] = q[f"n_{t}"].sum() / npairs
            r[f"Mb_per_pair_{t}"] = q[f"Mb_{t}"].sum() / npairs
            r[f"frac_pairs_with_segment_{t}"] = (q[f"n_{t}"] > 0).sum() / npairs
        res.append(r)
    return pd.DataFrame(res)
gsA = group_summary(A, "A_three_clades"); gsB = group_summary(Bl, "B_six_groups")
pd.concat([gsA, gsB]).to_csv(f"{ROOT}/results/ibd_{caller}_group_pair_summary.tsv", sep="\t", index=False)

# per-individual sharing with nasutus (and with laciniatus, glaucescens as references)
meta = pd.read_csv(META, sep="\t")
f4 = pd.read_csv(f"{SP}/results/s21_individual_nasutus_f4ratio.tsv", sep="\t")
ind = []
for partner in ("nasutus", "laciniatus", "glaucescens"):
    P = [s for s in samples if A[s] == partner]
    q = pairtab[(pairtab.id1.isin(P)) ^ (pairtab.id2.isin(P))].copy()
    q["focal"] = np.where(q.id1.isin(P), q.id2, q.id1)
    g = q.groupby("focal")
    d = pd.DataFrame(index=[s for s in samples if A[s] != partner])
    for t in THRESH:
        d[f"{partner}_Mb_per_partner_{t}"] = g[f"Mb_{t}"].sum().reindex(d.index).fillna(0) / len(P)
        d[f"{partner}_partners_with_segment_{t}"] = g[f"n_{t}"].apply(lambda x: (x > 0).sum()).reindex(d.index).fillna(0)
    d[f"{partner}_max_segment_Mb"] = g["maxMb_all"].max().reindex(d.index).fillna(0)
    ind.append(d)
ind = pd.concat(ind, axis=1)
ind.index.name = "sample"
ind = ind.reset_index()
ind["taxon_A"] = ind["sample"].map(A); ind["group_B"] = ind["sample"].map(Bl)
ind = ind.merge(meta[["BAM", "PopID", "PopCode", "Lat", "Long"]].rename(columns={"BAM": "sample"}), on="sample", how="left")
ind = ind.merge(f4[["sample", "nasutus_f4_ratio", "z"]].rename(columns={"z": "f4_z"}), on="sample", how="left")
# within-individual HBD (autozygosity) total
hb = []
for c in CHROMS:
    f = f"{ROOT}/work/{caller}/{c}.hbd.gz"
    try:
        h = pd.read_csv(f, sep="\t", header=None, compression="gzip", usecols=[0, 5, 6], names=["id", "start", "end"])
    except Exception:
        continue
    hb.append(h)
if hb:
    h = pd.concat(hb); h["Mb"] = (h.end - h.start + 1) / 1e6  # raw physical HBD (not accessibility-corrected)
    ind["HBD_total_Mb"] = ind["sample"].map(h.groupby("id").Mb.sum()).fillna(0)
ind.to_csv(f"{ROOT}/results/ibd_{caller}_per_individual_nasutus_sharing.tsv", sep="\t", index=False)

# length-class distribution for pairs with nasutus, per group (segments per individual pair by class)
dist = []
for design, lab in (("A_three_clades", A), ("B_six_groups", Bl)):
    s = seg.copy(); g1 = s.id1.map(lab); g2 = s.id2.map(lab)
    isn1, isn2 = g1 == "nasutus", g2 == "nasutus"
    s = s[isn1 ^ isn2]; other = np.where(isn1[isn1 ^ isn2], g2[isn1 ^ isn2], g1[isn1 ^ isn2])
    s = s.assign(group=other)
    cnt = pd.Series(lab).value_counts()
    for (grp, cl), q in s.groupby(["group", "cls"], observed=False):
        npairs = cnt[grp] * cnt["nasutus"]
        dist.append(dict(design=design, group=grp, length_class=cl, segments_per_pair=len(q) / npairs, Mb_per_pair=q.len_mb.sum() / npairs))
    # finer histogram (log10 bins) for plotting
pd.DataFrame(dist).to_csv(f"{ROOT}/results/ibd_{caller}_nasutus_length_classes.tsv", sep="\t", index=False)
# segment-level table of all nasutus x guttatus segments >= 0.25 Mb (for inspection)
s = seg[(seg.id1.map(A).eq("nasutus")) ^ (seg.id2.map(A).eq("nasutus"))]
s = s[s.len_mb >= 0.25].copy()
s["nasutus_id"] = np.where(s.id1.map(A).eq("nasutus"), s.id1, s.id2); s["other_id"] = np.where(s.id1.map(A).eq("nasutus"), s.id2, s.id1)
s["other_A"], s["other_B"] = s.other_id.map(A), s.other_id.map(Bl)
s[["nasutus_id", "other_id", "other_A", "other_B", "chrom", "start", "end", "raw_len_mb", "len_mb", "cls"]].to_csv(
    f"{ROOT}/results/ibd_{caller}_nasutus_segments_ge0.25Mb.tsv", sep="\t", index=False)
# log-length histogram for nasutus pairs (all lengths), per group B and A
bins = np.logspace(np.log10(0.001), np.log10(20), 40)
hist = []
for design, lab in (("A_three_clades", A), ("B_six_groups", Bl)):
    s = seg; g1 = s.id1.map(lab); g2 = s.id2.map(lab); isn1, isn2 = g1 == "nasutus", g2 == "nasutus"
    m = isn1 ^ isn2; other = np.where(isn1[m], g2[m], g1[m]); L = s.len_mb[m].values
    cnt = pd.Series(lab).value_counts()
    for grp in np.unique(other):
        h_, _ = np.histogram(L[other == grp], bins)
        for k in range(len(h_)):
            hist.append(dict(design=design, group=grp, bin_lo=bins[k], bin_hi=bins[k + 1], segments_per_pair=h_[k] / (cnt[grp] * cnt["nasutus"])))
pd.DataFrame(hist).to_csv(f"{ROOT}/results/ibd_{caller}_nasutus_length_histogram.tsv", sep="\t", index=False)
print("done")
