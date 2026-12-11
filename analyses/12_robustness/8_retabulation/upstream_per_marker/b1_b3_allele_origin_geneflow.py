#!/usr/bin/env python3
"""tests B1 and B3.

B1 allele origin: for every hard/soft window's highest-FST Relate-dated marker (derived = Porch-polarized), the derived
allele frequency in the focal group and in its paired group (existing all-131 Beagle phase; called genotypes only:
missing restored from the pre-phasing input). Categories in the partner group: absent (0), rare (<0.10), common (>=0.10).
Combined with the Relate-vs-FSC pre/post/ambiguous call.
B3 gene flow: share of focal hard vs soft windows that are strict introgression candidates (5% tails, any between-clade
partner; separate introgression analysis). Null: permute hard/soft labels among the focal group's sweep windows
within chromosomes (10,000)."""
import subprocess, json
import numpy as np, pandas as pd

SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
OUT = f'{SS}/hardsoft_colonization_hypotheses_20261112/results'
PH = f'{SS}/h12_results_collected/h12_h2h1_100kb/snpable_masked/phased/by_chr/six_focal.{{c}}.variant_only.no_maf.snpable_masked.beagle_phased.vcf.gz'
UN = f'{SS}/ld_decay_six_focal_poplddecay_snpable_filtered/vcf/by_chr/six_focal.{{c}}.variant_only.no_maf.snpable_filtered.vcf.gz'
POP = f'{SS}/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv'
G = {('north', 'anc'): 'north_anc_node672', ('north', 'der'): 'north_der_node968', ('coast', 'anc'): 'coast_anc_node997',
     ('coast', 'der'): 'coast_der_node1057', ('south', 'anc'): 'south_anc_node1145_noSCH', ('south', 'der'): 'south_der_node1194'}
rng = np.random.default_rng(20261113)
pm = dict(l.split()[:2] for l in open(POP) if l.strip())

# ---------------- B1 ----------------
R = pd.read_csv(f'{SS}/relate_three_pair_FSC_comparison_20261111/results/dated_marker_classifications.tsv', sep='\t')
R = R[(R.marker_recipe == 'maximum_Hudson_FST_sensitivity') & R.age_median.notna()].copy()
R['focal'] = [G[(p, t)] for p, t in zip(R.pair, R.target)]
R['partner'] = [G[(p, 'der' if t == 'anc' else 'anc')] for p, t in zip(R.pair, R.target)]
freq = {}
for ch, d in R.groupby('chrom'):
    pos = sorted(set(d.position1))
    reg = ','.join(f'{ch}:{p}-{p}' for p in pos)
    S = subprocess.run(['bcftools', 'query', '-l', PH.format(c=ch)], capture_output=True, text=True, check=True).stdout.split()
    hap = {}
    for l in subprocess.run(['bcftools', 'query', '-r', reg, '-f', '%POS\t%REF\t%ALT[\t%TGT]\n', PH.format(c=ch)], capture_output=True, text=True, check=True).stdout.splitlines():
        f = l.split('\t')
        if len(f[1]) == 1 and len(f[2]) == 1: hap[int(f[0])] = [g.split('|') for g in f[3:]]
    SU = subprocess.run(['bcftools', 'query', '-l', UN.format(c=ch)], capture_output=True, text=True, check=True).stdout.split()
    miss = {}
    for l in subprocess.run(['bcftools', 'query', '-r', reg, '-f', '%POS\t%REF\t%ALT[\t%GT]\n', UN.format(c=ch)], capture_output=True, text=True, check=True).stdout.splitlines():
        f = l.split('\t')
        if len(f[1]) == 1 and len(f[2]) == 1: miss[int(f[0])] = {s for s, g in zip(SU, f[3:]) if '.' in g}
    for p, h in hap.items():
        for grp in set(pm.values()):
            al = [b for s, gt in zip(S, h) if pm.get(s) == grp and s not in miss.get(p, set()) for b in gt]
            freq[(ch, p, grp)] = al
def fr(ch, p, grp, base):
    a = freq.get((ch, p, grp)); return np.nan if not a else sum(x == base for x in a) / len(a)
R['f_focal'] = [fr(c, p, g, b) for c, p, g, b in zip(R.chrom, R.position1, R.focal, R.derived)]
R['f_partner'] = [fr(c, p, g, b) for c, p, g, b in zip(R.chrom, R.position1, R.partner, R.derived)]
R['partner_state'] = pd.cut(R.f_partner, [-1e-9, 1e-9, 0.1, 1.0001], labels=['absent', 'rare_lt0.10', 'common_ge0.10'])
R.to_csv(f'{OUT}/B1_marker_partner_frequency.tsv.gz', sep='\t', index=False)
b1 = (R.dropna(subset=['f_partner']).groupby(['pair', 'target', 'window_class'])
        .agg(n=('position1', 'size'), median_f_focal=('f_focal', 'median'), median_f_partner=('f_partner', 'median'),
             absent=('partner_state', lambda s: (s == 'absent').mean()), rare=('partner_state', lambda s: (s == 'rare_lt0.10').mean()),
             common=('partner_state', lambda s: (s == 'common_ge0.10').mean()),
             post=('interval_assignment', lambda s: (s == 'post').mean()), pre=('interval_assignment', lambda s: (s == 'pre').mean()))
        .reset_index())
b1.to_csv(f'{OUT}/B1_allele_origin_summary.tsv', sep='\t', index=False)
x = R.dropna(subset=['f_partner'])
b1x = pd.crosstab([x.pair, x.target, x.window_class], [x.partner_state, x.interval_assignment])
b1x.to_csv(f'{OUT}/B1_partner_state_by_prepost.tsv', sep='\t')

# ---------------- B3 ----------------
W = pd.read_csv(f'{SS}/introgression_sweep_windows_20261111/results/window_focal_other_stats.tsv.gz', sep='\t',
                usecols=['focal', 'other', 'chrom', 'start0', 'focal_class', 'comparison', 'low_data_flag'])
W = W[(W.comparison == 'between_clade') & ~W.low_data_flag & W.focal_class.isin(['hard', 'soft'])]
C = pd.read_csv(f'{SS}/introgression_sweep_windows_20261111/results/potential_introgression_windows_by_window.tsv', sep='\t')
cand = set(zip(C.focal, C.chrom, C.start0))
b3 = []
for g, d in W.drop_duplicates(['focal', 'chrom', 'start0']).groupby('focal'):
    d = d.sort_values(['chrom', 'start0']).reset_index(drop=True)
    y = np.array([(g, c, s) in cand for c, s in zip(d.chrom, d.start0)]); soft = (d.focal_class == 'soft').values
    obs = y[soft].mean() - y[~soft].mean() if soft.any() and (~soft).any() else np.nan
    null = []
    for _ in range(10000):
        lab = soft.copy()
        for c in d.chrom.unique():
            ix = np.where(d.chrom.values == c)[0]; lab[ix] = rng.permutation(lab[ix])
        null.append(y[lab].mean() - y[~lab].mean())
    null = np.array(null)
    b3.append(dict(focal=g, n_hard=int((~soft).sum()), n_soft=int(soft.sum()), cand_rate_hard=y[~soft].mean(), cand_rate_soft=y[soft].mean(),
                   soft_minus_hard=obs, p_two_sided=(1 + (np.abs(null) >= abs(obs)).sum()) / 10001))
B3 = pd.DataFrame(b3); B3.to_csv(f'{OUT}/B3_introgression_soft_vs_hard.tsv', sep='\t', index=False)
json.dump(dict(status='complete', analysis='', tests=['B1', 'B3'],
               outputs=['B1_marker_partner_frequency.tsv.gz', 'B1_allele_origin_summary.tsv', 'B1_partner_state_by_prepost.tsv', 'B3_introgression_soft_vs_hard.tsv']),
          open(f'{OUT}/B1_B3_completion.json', 'w'), indent=1)
pd.set_option('display.width', 250)
print(b1.round(3).to_string(index=False)); print(B3.round(4).to_string(index=False))
