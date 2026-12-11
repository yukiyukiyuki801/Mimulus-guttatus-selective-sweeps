#!/usr/bin/env python3
"""hard/soft tests B8 and B9.
B8 (population-scaled mutation supply, Pennings & Hermisson 2006): soft sweeps from new mutation or standing variation become
likely when theta = 4*Ne*mu (per site, diploid Ne) times the mutational target is large. For each group, the harmonic-mean
diploid Ne of its fitted single-population moments history (the diPloSHIC background; Coast ancestral uses the replacement
history) over windows of 0-20k, 20k-100k, 100k-250k and 0-250k generations before present is compared with the observed hard
share. Prediction: groups with larger Ne during the sweep period are softer.
B9 (mating system): genome-wide inbreeding F = 1 - Ho/He per group from called genotypes at 300,000 random sites of the
species-level merged VCF (all 131 focal samples; genotype DP>=3), per group and per individual. Prediction if selfing makes
sweeps look harder: ancestral (hard-dominated) groups have higher F."""
import json, subprocess, numpy as np, pandas as pd
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; OUT = f'{SS}/hardsoft_colonization_hypotheses_20261112/results'
G = ['north_anc_node672', 'north_der_node968', 'south_anc_node1145_noSCH', 'south_der_node1194', 'coast_anc_node997', 'coast_der_node1057']
HARD = {'north_anc_node672': .6673, 'north_der_node968': .0505, 'south_anc_node1145_noSCH': .5963, 'south_der_node1194': .4530, 'coast_anc_node997': .1832, 'coast_der_node1057': .3100}
hist = {}
for g in G:
    h = json.load(open(f'{SS}/diploshic_single_cnn_s001_20261101/groups/{g}/production/design/background.json'))['history']['backward_epochs']
    hist[g] = [(e['age_generations'], e['Ne']) for e in h]
hist['coast_anc_node997'] = [(0, 961.396377), (37.646430, 363099.981820), (141912.001969, 181922.582227)]  # replacement history (AGENTS.md)
def hm(ep, a, b):
    t = np.linspace(a, b, 20001); ne = np.array([[n for s, n in ep if s <= x][-1] for x in t]); return float(1 / np.mean(1 / ne))
rows = []
for g in G:
    r = dict(group=g, hard_share=HARD[g], history=';'.join(f'{s:.0f}:{n:.0f}' for s, n in hist[g]))
    for a, b in ((0, 20000), (20000, 100000), (100000, 250000), (0, 250000)): r[f'hmNe_{a//1000}k_{b//1000}k'] = hm(hist[g], a, b)
    rows.append(r)
B8 = pd.DataFrame(rows); B8.to_csv(f'{OUT}/B8_Ne_vs_hard_share.tsv', sep='\t', index=False)
# B9
V = f'{SS}/species_level_introgression_20261113/dsuite/vcf'
pm = pd.read_csv(f'{SS}/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv', sep='\t', header=None, names=['s', 'g']).set_index('s').g
open('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/work/b8b9/b9_samples.txt', 'w').write('\n'.join(pm.index) + '\n')
DOS = {'0/0': 0, '0|0': 0, '0/1': 1, '1/0': 1, '0|1': 1, '1|0': 1, '1/1': 2, '1|1': 2}
rng = np.random.default_rng(20261114); Gt = []; names = None
for c in range(1, 15):
    f = f'{V}/Chr_{c:02d}.vcf.gz'
    txt = subprocess.run(['bash', '-lc', f"module load BCFtools/1.21-GCC-12.2.0; bcftools view -S /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/work/b8b9/b9_samples.txt -Ou {f} | bcftools view -c1 -C1:minor -Ou | bcftools query -f '[%GT\\t]\\n' | awk 'NR%25==0'"], capture_output=True, text=True).stdout
    if names is None: names = subprocess.run(['bash', '-lc', f"module load BCFtools/1.21-GCC-12.2.0; bcftools view -h -S /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/work/b8b9/b9_samples.txt {f} | bcftools query -l"], capture_output=True, text=True).stdout.split()
    for l in txt.splitlines(): Gt.append([DOS.get(x, -1) for x in l.rstrip('\t').split('\t')])
Gt = np.array(Gt); grp = pm.loc[names].values; rows = []
for g in G:
    X = Gt[:, grp == g].astype(float); X[X < 0] = np.nan
    p = np.nanmean(X, 1) / 2; n = (~np.isnan(X)).sum(1); ok = (n >= 6) & (p > 0) & (p < 1)
    He = 2 * p * (1 - p) * 2 * n / (2 * n - 1); Ho = np.nanmean(X == 1, 1)
    Fg = 1 - np.nansum(Ho[ok]) / np.nansum(He[ok])
    ind = [1 - np.nanmean(X[ok, j] == 1) / np.nanmean(He[ok][~np.isnan(X[ok, j])]) for j in range(X.shape[1])]
    rows.append(dict(group=g, hard_share=HARD[g], n_sites=int(ok.sum()), F_group=Fg, F_ind_median=float(np.nanmedian(ind)), F_ind_min=float(np.nanmin(ind)), F_ind_max=float(np.nanmax(ind))))
B9 = pd.DataFrame(rows); B9.to_csv(f'{OUT}/B9_inbreeding_vs_hard_share.tsv', sep='\t', index=False)
json.dump(dict(status='complete', analysis='', tests=['B8', 'B9'], n_sites_B9=int(len(Gt))), open(f'{OUT}/B8_B9_completion.json', 'w'), indent=1)
pd.set_option('display.width', 250); print(B8.round(0).to_string(index=False)); print(B9.round(3).to_string(index=False))
