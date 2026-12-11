#!/usr/bin/env python3
"""P2 collect + compare: est-sfs P(major ancestral) for A (Porch only) and B (tilingii + Porch), parsed as in the user's
scripts/349 (column 3 of p-anc). Ancestral call = major if P > 0.5 else minor. Compared with the Porch-homozygous
polarisation of the Relate pair-input SNPs, overall, by pooled pair frequency of the -derived allele, and at the Q2
selection-window sweep markers. Writes results/P2_estsfs_polarity_comparison.tsv and work/p2/sites_estsfs.tsv.gz."""
import glob, re, numpy as np, pandas as pd
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
W = f'{SS}/hardsoft_colonization_hypotheses_20261112'
def panc(p):
    o = {}
    for l in open(p):
        if not l.strip() or l.startswith('0 '): continue
        f = l.split()
        if len(f) >= 3 and f[0].isdigit(): o[int(f[0])] = float(f[2])
    return o
rows = []
for sf in glob.glob(f'{W}/work/p2/Chr_*.n*.sites.tsv'):
    b = sf[:-len('.sites.tsv')]; ch = re.search(r'(Chr_\d+)', sf).group(1)
    s = pd.read_csv(sf, sep='\t')
    for v in 'AB':
        try: d = panc(f'{b}.{v}.panc')
        except FileNotFoundError: d = {}
        s[f'P_{v}'] = s.local_site.map(d)
    s['chrom'] = ch; rows.append(s)
S = pd.concat(rows, ignore_index=True)
for v in 'AB': S[f'anc_{v}'] = np.where(S[f'P_{v}'].isna(), '', np.where(S[f'P_{v}'] > .5, S.major, S.minor))
S.to_csv(f'{W}/work/p2/sites_estsfs.tsv.gz', sep='\t', index=False)
SRC = {'north': f'{SS}/relate_north_current_windows_20261107/inputs', 'coast': f'{SS}/relate_coast_south_extension_20261110/coast/inputs',
       'south': f'{SS}/relate_coast_south_extension_20261110/south/inputs'}
out = []
def summ(x, **k):
    r = dict(**k, n=len(x))
    for v in 'AB':
        ok = x[f'anc_{v}'] != ''
        r[f'{v}_n_estimated'] = int(ok.sum()); r[f'{v}_agree_with_Porch_polarization'] = (x.anc_porch[ok] == x[f'anc_{v}'][ok]).mean()
        r[f'{v}_uncertain_0.2-0.8'] = ((x[f'P_{v}'] > .2) & (x[f'P_{v}'] < .8)).mean()
    ok = (x.anc_A != '') & (x.anc_B != ''); r['A_vs_B_agree'] = (x.anc_A[ok] == x.anc_B[ok]).mean()
    out.append(r)
Q = pd.read_csv(f'{W}/results/Q2_marker_origin.tsv', sep='\t', usecols=['pair', 'chrom', 'position1', 'marker_recipe', 'selection_window'])
for pair, root in SRC.items():
    parts = []
    for f in sorted(glob.glob(f'{root}/Chr_*/block_*.npz')):
        with np.load(f) as z:
            parts.append(pd.DataFrame(dict(chrom=f.split('/')[-2], pos=z['positions'].astype(int) + 1, REF=z['REF'], ALT=z['ALT'], flip=z['flip'],
                                           fa=z['freq_anc'], fd=z['freq_der'], na=z['called_anc'], nd=z['called_der'])))
    P = pd.concat(parts); P['anc_porch'] = np.where(P.flip, P.ALT, P.REF)
    P['der_freq'] = (P.fa * P.na + P.fd * P.nd) / (P.na + P.nd)
    M = P.merge(S[['chrom', 'pos', 'P_A', 'P_B', 'anc_A', 'anc_B', 'tilingii', 'porch']], on=['chrom', 'pos'], how='inner')
    summ(M, pair=pair, stratum='all')
    for lo, hi in [(0, .1), (.1, .5), (.5, .9), (.9, 1.01)]:
        summ(M[(M.der_freq >= lo) & (M.der_freq < hi)], pair=pair, stratum=f'-derived freq {lo}-{min(hi, 1)}')
    for rec, q in Q[(Q.pair == pair) & Q.selection_window].groupby('marker_recipe'):
        summ(M.merge(q.rename(columns={'position1': 'pos'})[['chrom', 'pos']].drop_duplicates(), on=['chrom', 'pos']), pair=pair, stratum=f'Q2 markers {rec}')
O = pd.DataFrame(out); O.to_csv(f'{W}/results/P2_estsfs_polarity_comparison.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print(O.round(3).to_string(index=False))
