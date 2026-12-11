"""inbreeding-robust population diversity for Fig 1.
Per merged population (new_pop, >= 4 accepted guttatus plants, any cross type): expected heterozygosity He from ONE random allele per
individual (pseudohaploid; an inbred / selfed plant then contributes one haplotype, so within-individual homozygosity cannot lower He),
unbiased He = n/(n-1) * (1 - p^2 - q^2) averaged over SNPs with >= 4 called plants in that population. SNPs: the 4-fold LD-pruned panel
(fastmixture_shared_snps/guttatus_4fold_ldpruned_667; 120,365 SNPs). 10 random allele draws averaged (seed 20261205).
Output results/population_He_pseudohaploid.tsv (population, clade, n, lat, long, He)."""
import numpy as np, pandas as pd
F = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4'; O = f'{F}/paper_figures_plosbio_20261204'
pre = f'{F}/fastmixture_shared_snps/guttatus_4fold_ldpruned_667'
fam = pd.read_csv(pre + '.fam', sep=r'\s+', header=None); n = len(fam); m = sum(1 for _ in open(pre + '.bim'))
raw = np.fromfile(pre + '.bed', dtype=np.uint8)[3:].reshape(m, -1)
codes = np.unpackbits(raw[:, :, None], axis=2, bitorder='little').reshape(m, -1, 4, 2)   # 2 bits per sample
b = codes.reshape(m, -1, 2)[:, :n, :]; v = b[:, :, 0].astype(np.int8) + 2 * b[:, :, 1].astype(np.int8)
G = np.select([v == 0, v == 2, v == 3], [2, 1, 0], -1).astype(np.int8)   # PLINK: 00 hom A1, 10 het, 11 hom A2, 01 missing; count of A1
ind = pd.read_csv(f'{F}/population_structure/tess3_k3_fastmixture_comparison_20261108/results/TESS3_K3_individual_ancestry_aligned.tsv', sep='\t')
meta = pd.read_csv(f'{F}/selection_scans/sample_crosstype_audit_20261203/results/six_group_and_662_heterozygosity.tsv', sep='\t')[['BAM', 'new_pop']]
ind = ind.merge(meta, on='BAM', how='left'); idx = {b: i for i, b in enumerate(fam[1])}
ind['col'] = ind.BAM.map(idx); ind = ind.dropna(subset=['col', 'new_pop']); ind['col'] = ind.col.astype(int)
rng = np.random.default_rng(20261205); rows = []
for pop, d in ind.groupby('new_pop'):
    if len(d) < 4: continue
    g = G[:, d.col.values]; ok = g >= 0; hes = []
    for _ in range(10):
        a = np.where(g == 1, rng.integers(0, 2, g.shape), g // 2).astype(float); a[~ok] = np.nan   # one allele (1 = A1)
        nn = np.sum(~np.isnan(a), 1); p = np.nanmean(a, 1); keep = nn >= 4
        hes.append(np.mean((nn[keep] / (nn[keep] - 1)) * 2 * p[keep] * (1 - p[keep])))
    rows.append(dict(new_pop=pop, clade=d.iqtree_three_clade.iloc[0], n=len(d), Lat=d.Lat.mean(), Long=d.Long.mean(), He=float(np.mean(hes))))
R = pd.DataFrame(rows); R.to_csv(f'{O}/results/population_He_pseudohaploid.tsv', sep='\t', index=False); print(R.groupby('clade').He.describe().round(4))
