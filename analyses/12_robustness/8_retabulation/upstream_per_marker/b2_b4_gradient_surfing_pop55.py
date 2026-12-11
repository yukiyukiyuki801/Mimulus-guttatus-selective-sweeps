#!/usr/bin/env python3
"""hard/soft tests B2 and B4 (one chromosome per run). 55-population version (8 Dec 2026): identical to
b2_b4_gradient_surfing.py except that populations are the paper's 55 GEA populations
(population_diversity_662_corrected_4fold/merged50km_cladeaware_max20_min4: same clade, sites within 50 km merged, split above 20 plants,
>= 4 plants; 559 of the 662 guttatus), population coordinate = population centre from its population_metadata.tsv. Plants outside the
55 populations are not used. Outputs work/b2b4_pop55/; the old new_pop outputs (work/b2b4/) are kept.
Markers: the highest-FST Relate-dated marker of every hard/soft window of the six focal groups
(relate_three_pair_FSC_comparison_20261111, Porch-polarised derived base).
Populations: all 662 guttatus of the marker's clade (iqtree_three_clade), grouped by population (old version: new_pop; coordinate = mean of
its samples [pop55 version: see above]; core = mean coordinate of the clade's ANCESTRAL focal group; distance = great-circle km from the core.
Genotypes: species-level merged all-sites VCFs (species_level_introgression_20261113/dsuite/vcf; genotype DP>=3,
SNPable, Porch polarised).
B2 (softness gradient): in each population with >= 2 homozygous derived carriers and >= 4 called samples, carrier diversity =
mean pairwise genotype distance among homozygous carriers / mean among all called samples, over +-25 kb around the marker
(low = one haplotype background, hard-like; ~1 = many backgrounds, soft-like). Spearman rho with distance across populations
(>= 4 populations). Colonization-range prediction: rho > 0 (softer farther from the core), strongest for derived soft windows.
B4 (surfing vs selection): derived-allele frequency per population (>= 3 called samples); Spearman rho with distance;
null = up to 200 random SNPs (pool 30,000 per chromosome) of the same chromosome with clade-wide derived frequency within +-0.05, same populations; percentile
of |rho|. Surfing alone gives clines matching the null; selection gives clines stronger than frequency-matched neutral SNPs."""
import subprocess, sys, numpy as np, pandas as pd
from scipy.stats import spearmanr
CHR = sys.argv[1]
B = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4'; SS = f'{B}/selection_scans'
V = f'{SS}/species_level_introgression_20261113/dsuite/vcf/{CHR}.vcf.gz'
OUT = f'{SS}/hardsoft_colonization_hypotheses_20261112/work/b2b4_pop55'
rng = np.random.default_rng(20261114 + int(CHR[-2:]))
bash = lambda c: subprocess.run(['bash', '-lc', 'module load BCFtools/1.21-GCC-12.2.0; ' + c], capture_output=True, text=True).stdout
meta = pd.read_csv(f'{B}/iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv').set_index('BAM')
g662 = [l.strip() for l in open(f'{B}/diversity_4fold_callable_no_maf_662_corrected/samples/guttatus_662.samples.txt')]
pm = pd.read_csv(f'{SS}/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv', sep='\t', header=None, names=['s', 'g']).set_index('s').g
CL = {'north': 'northern', 'south': 'southern', 'coast': 'coastal'}
ANC = {'north': 'north_anc_node672', 'south': 'south_anc_node1145_noSCH', 'coast': 'coast_anc_node997'}
names = bash(f'bcftools query -l {V}').split(); col = {s: i for i, s in enumerate(names)}
# marker windows: Hutchinson unfiltered all-sites VCF, 662 guttatus, SNPable k80, genotype DP>=3, biallelic SNP QUAL>=30
HUT = f'{B}/smcpp_runs/smcpp_final/vcf/hutchinson_unfiltered.vcf.gz'; G662 = f'{B}/diversity_4fold_callable_no_maf_662_corrected/samples/guttatus_662.samples.txt'
MASK = f'{B}/smcpp_runs/smcpp_final/mask/Mimulus_guttatus_var_IM62_v3.snpable_k80.missing.sorted.merged.bed.gz'
hnames = bash(f'bcftools view -h -S {G662} {HUT} | bcftools query -l').split()
HMAP = np.array([hnames.index(n) if n in hnames else 0 for n in names]); HOK = np.array([n in hnames for n in names])


def hav(lat1, lon1, lat2, lon2):
    p = np.pi / 180; a = np.sin((lat2 - lat1) * p / 2) ** 2 + np.cos(lat1 * p) * np.cos(lat2 * p) * np.sin((lon2 - lon1) * p / 2) ** 2
    return 12742 * np.arcsin(np.sqrt(a))


PD = f'{B}/population_diversity_662_corrected_4fold/merged50km_cladeaware_max20_min4'
P55 = pd.read_csv(PD + '.sample_metadata.tsv', sep='\t').set_index('sample')
C55 = pd.read_csv(PD + '.population_metadata.tsv', sep='\t').set_index('population')
clade = {}
for c, lab in CL.items():
    s = [x for x in P55.index if P55.loc[x, 'iqtree_three_clade'] == lab]
    assert all(x in col for x in s), 'sample missing from merged VCF'
    a = [x for x in pm.index[pm == ANC[c]] if x in meta.index]
    core = meta.loc[a, ['Lat', 'Long']].mean()
    pops = P55.loc[s, 'population'].values
    pc = C55.loc[sorted(set(pops)), ['latitude', 'longitude']].rename(columns={'latitude': 'Lat', 'longitude': 'Long'})
    pc['dist_km'] = hav(core.Lat, core.Long, pc.Lat, pc.Long)
    clade[c] = dict(samples=s, idx=np.array([col[x] for x in s]), pops=pops, popdist=pc.dist_km.to_dict())
POR = col['Porch']
DOS = {'0/0': 0., '0|0': 0., '0/1': 1., '1/0': 1., '0|1': 1., '1|0': 1., '1/1': 2., '1|1': 2.}


def parse(txt):
    pos, ref, alt, G = [], [], [], []
    for l in txt.splitlines():
        f = l.split('\t'); pos.append(int(f[0])); ref.append(f[1]); alt.append(f[2]); G.append([DOS.get(x, np.nan) for x in f[3:]])
    return np.array(pos), np.array(ref), np.array(alt), np.array(G) if G else np.zeros((0, len(names)))


Rl = pd.read_csv(f'{SS}/relate_three_pair_FSC_comparison_20261111/results/dated_marker_classifications.tsv', sep='\t')
Rl = Rl[(Rl.marker_recipe == 'maximum_Hudson_FST_sensitivity') & Rl.window_class.isin(['hard', 'soft']) & (Rl.chrom == CHR)].drop_duplicates(['pair', 'target', 'chrom', 'position1'])
# neutral pool: 30000 random merged-VCF sites on this chromosome, Porch-polarised
allpos = np.array(bash(f"bcftools query -f '%POS\\n' {V}").split(), int)
pick = np.sort(rng.choice(allpos, min(30000, len(allpos)), replace=False))
open(f'{OUT}/{CHR}.neutral.pos', 'w').write(''.join(f'{CHR}\t{p}\n' for p in pick))
npos, nref, nalt, NG = parse(bash(f"bcftools query -R {OUT}/{CHR}.neutral.pos -f '%POS\\t%REF\\t%ALT[\\t%GT]\\n' {V}"))
NG = np.where((NG[:, [POR]] == 2), 2 - NG, NG)  # derived = non-Porch allele (Porch homozygous by construction)


def popfreq(dos, c):
    d = clade[c]; x = dos[d['idx']]; df = pd.DataFrame(dict(pop=d['pops'], x=x)).dropna()
    g = df.groupby('pop').x.agg(['mean', 'size']); g = g[g['size'] >= 3]
    return (g['mean'] / 2), np.array([d['popdist'][p] for p in g.index])


rows = []
for r in Rl.itertuples():
    c = r.pair; d = clade[c]
    txt = bash(f"bcftools view -r {CHR}:{max(1, r.position1 - 25000)}-{r.position1 + 25000} -S {G662} -T ^{MASK} -Ou {HUT} | bcftools filter -S . -e 'FMT/DP<3' -Ou | bcftools view -m2 -M2 -v snps -i 'QUAL>=30' -Ou | bcftools query -f '%POS\\t%REF\\t%ALT[\\t%GT]\\n'")
    pos, ref, alt, Gm = parse(txt)
    Gm = Gm[:, HMAP] if len(Gm) else np.zeros((0, len(names)))
    if len(pos) == 0 or r.position1 not in set(pos): rows.append(dict(pair=c, target=r.target, window_class=r.window_class, chrom=CHR, position1=r.position1, status='marker_not_in_merged_vcf')); continue
    i = int(np.where(pos == r.position1)[0][0])
    if r.derived not in (ref[i], alt[i]): rows.append(dict(pair=c, target=r.target, window_class=r.window_class, chrom=CHR, position1=r.position1, status='allele_mismatch')); continue
    dm = Gm[i] if r.derived == alt[i] else 2 - Gm[i]
    # B4
    f, dist = popfreq(dm, c); out = dict(pair=c, target=r.target, window_class=r.window_class, chrom=CHR, position1=r.position1, status='ok',
                                          n_pops_freq=len(f), clade_freq=float(np.nanmean(dm[d['idx']]) / 2))
    if len(f) >= 5 and f.std() > 0:
        rho = spearmanr(f, dist).correlation; out['B4_rho'] = rho
        nf = np.nanmean(NG[:, d['idx']], 1) / 2; mt = np.where(np.abs(nf - out['clade_freq']) <= .05)[0]
        if len(mt) > 200: mt = rng.choice(mt, 200, replace=False)
        null = []
        for j in mt:
            f2, d2 = popfreq(NG[j], c)
            if len(f2) >= 5 and f2.std() > 0: null.append(spearmanr(f2, d2).correlation)
        null = np.array(null); out['B4_n_null'] = len(null)
        if len(null) >= 20: out['B4_abs_pct'] = float(np.mean(np.abs(null) <= abs(rho))); out['B4_null_median_rho'] = float(np.median(null))
    # B2
    sub = Gm[:, d['idx']]; carr = dm[d['idx']]
    dfp = pd.DataFrame(dict(pop=d['pops'], c=carr)); res = []
    for p, ix in dfp.groupby('pop').groups.items():
        ix = np.array([dfp.index.get_loc(k) for k in ix]); called = ix[~np.isnan(carr[ix])]; hom = called[carr[called] == 2]
        if len(called) < 4 or len(hom) < 2: continue
        X = sub[:, called]; H = sub[:, hom]
        def mpd(Y):
            n = Y.shape[1]; v = []
            for a in range(n):
                for b in range(a + 1, n):
                    m = ~np.isnan(Y[:, a]) & ~np.isnan(Y[:, b])
                    if m.sum() > 20: v.append(np.abs(Y[m, a] - Y[m, b]).mean() / 2)
            return np.mean(v) if v else np.nan
        tot = mpd(X); car_ = mpd(H)
        if tot and np.isfinite(tot) and tot > 0 and np.isfinite(car_): res.append((car_ / tot, d['popdist'][p]))
    out['B2_n_pops'] = len(res)
    if len(res) >= 4:
        a = np.array(res); out['B2_rho'] = spearmanr(a[:, 0], a[:, 1]).correlation; out['B2_mean_rel_carrier_div'] = float(a[:, 0].mean())
    rows.append(out)
pd.DataFrame(rows).to_csv(f'{OUT}/{CHR}.tsv', sep='\t', index=False)
print(CHR, len(rows))
