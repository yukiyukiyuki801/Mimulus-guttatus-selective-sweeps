"""inbreeding-robust population diversity for Fig 1.
Per GEA population (the paper's 55 populations: population_diversity_662_corrected_4fold/merged50km_cladeaware_max20_min4, 559 plants; same clade, sites within 50 km merged, split above 20, >= 4 plants): expected heterozygosity He from ONE random allele per
individual (pseudohaploid; an inbred / selfed plant then contributes one haplotype, so within-individual homozygosity cannot lower He),
unbiased He = n/(n-1) * (1 - p^2 - q^2) averaged over SNPs with >= 4 called plants in that population. SNPs: the 4-fold LD-pruned panel
(fastmixture_shared_snps/guttatus_4fold_ldpruned_667; 120,365 SNPs). 10 random allele draws averaged (seed 20261205).
Output results/population_He_pseudohaploid_pop55.tsv (population, clade, n, lat, long = population centre, He). The old new_pop version
(pop_he_pseudohaploid.py, population_He_pseudohaploid.tsv) is kept unchanged."""
import numpy as np, pandas as pd
F = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4'; O = f'{F}/paper_figures_plosbio_20261204'
pre = f'{F}/fastmixture_shared_snps/guttatus_4fold_ldpruned_667'
fam = pd.read_csv(pre + '.fam', sep=r'\s+', header=None); n = len(fam); m = sum(1 for _ in open(pre + '.bim'))
raw = np.fromfile(pre + '.bed', dtype=np.uint8)[3:].reshape(m, -1)
codes = np.unpackbits(raw[:, :, None], axis=2, bitorder='little').reshape(m, -1, 4, 2)   # 2 bits per sample
b = codes.reshape(m, -1, 2)[:, :n, :]; v = b[:, :, 0].astype(np.int8) + 2 * b[:, :, 1].astype(np.int8)
G = np.select([v == 0, v == 2, v == 3], [2, 1, 0], -1).astype(np.int8)   # PLINK: 00 hom A1, 10 het, 11 hom A2, 01 missing; count of A1
PD = f'{F}/population_diversity_662_corrected_4fold/merged50km_cladeaware_max20_min4'
ind = pd.read_csv(PD + '.sample_metadata.tsv', sep='\t')[['sample', 'population', 'iqtree_three_clade']]
cen = pd.read_csv(PD + '.population_metadata.tsv', sep='\t').set_index('population')
idx = {b: i for i, b in enumerate(fam[1])}
ind['col'] = ind['sample'].map(idx); assert ind.col.notna().all(); ind['col'] = ind.col.astype(int)
rng = np.random.default_rng(20261205); rows = []
for pop, d in ind.groupby('population'):
    if len(d) < 4: continue
    g = G[:, d.col.values]; ok = g >= 0; hes = []
    for _ in range(10):
        a = np.where(g == 1, rng.integers(0, 2, g.shape), g // 2).astype(float); a[~ok] = np.nan   # one allele (1 = A1)
        nn = np.sum(~np.isnan(a), 1); p = np.nanmean(a, 1); keep = nn >= 4
        hes.append(np.mean((nn[keep] / (nn[keep] - 1)) * 2 * p[keep] * (1 - p[keep])))
    rows.append(dict(population=pop, clade=d.iqtree_three_clade.iloc[0], n=len(d), Lat=cen.loc[pop, 'latitude'], Long=cen.loc[pop, 'longitude'], He=float(np.mean(hes))))
R = pd.DataFrame(rows); R.to_csv(f'{O}/results/population_He_pseudohaploid_pop55.tsv', sep='\t', index=False); print(R.groupby('clade').He.describe().round(4))
