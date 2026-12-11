#!/usr/bin/env python3
"""Window candidates for trios passing the genome-wide gate (results/genomewide_gate.tsv).
Primary: fixed 50-kb diPloSHIC-grid windows with Dsuite-identical D/f_d/f_dM (s6d; parity with native Dinvestigate
max |diff| 5e-7). Tested windows: >= 100 usable (ABBA+BABA>0) sites (Martin et al. 2015 minimum).
Block-permutation null: 1,000,000 pseudo-windows of 10 random 5-kb blocks (same trio, blocks with >= 10 sites);
p = (1 + #null >= obs)/(N+1); BH within trio. Candidate: q < 0.05, f_dM in the trio's top 1%, D > 0 and
dxy(recipient, donor) < dxy(P1, donor) (Martin et al. 2015 support). Sensitivity: native Dsuite Dinvestigate fixed-SNP
windows (1000/500 and 2000/1000 usable SNPs): the maximum f_dM among SNP windows overlapping each 50-kb window and its
percentile in that trio's SNP-window distribution. Overlay: diPloSHIC classes of the recipient's two groups (circular-shift
enrichment, 10,000 permutations) and the earlier within-guttatus candidates."""
import glob, json, numpy as np, pandas as pd
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113'
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
NPERM, MIN_USABLE = 1_000_000, 100
rng = np.random.default_rng(20261113)
G = pd.read_csv(f'{R}/results/selected_window_trios.tsv', sep='\t'); G = G[G.pass_gate]


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]; return np.minimum(q, 1)


F = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob(f'{R}/dsuite/fixed50kb/*.fixed50kb.tsv.gz'))])
S5 = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob(f'{R}/dsuite/fixed50kb/*.sub5kb.tsv.gz'))])
cal = []
for f in sorted(glob.glob(f'{R}/work/chunks/*.npz')):
    z = np.load(f); cal.append(pd.DataFrame(dict(chrom=f.split('/')[-1][:6], start0=z['win_start0'], n_callable=z['win_callable'])))
cal = pd.concat(cal).groupby(['chrom', 'start0']).n_callable.sum().reset_index()
F = F.merge(cal, on=['chrom', 'start0'], how='left')
F['D'] = (F.ABBA - F.BABA) / (F.ABBA + F.BABA); F['f_d'] = (F.ABBA - F.BABA) / F.fd_den; F['f_dM'] = (F.ABBA - F.BABA) / F.fdM_den
F['d_f'] = F.df_num / F.df_den; F['dxy_P2P3'] = F.dxy23_sum / F.n_callable; F['dxy_P1P3'] = F.dxy13_sum / F.n_callable


def snp_windows(size):
    out = []
    for f in glob.glob(f'{R}/dsuite/out/dinvestigate_fixedSNP/w{size}/Chr_*/*_localFstats__{size}_{size // 2}.txt'):
        t = f.split('/')[-1].split('_localFstats')[0]; x = pd.read_csv(f, sep='\t'); x['trio'] = t; out.append(x)
    W = pd.concat(out); W['pct'] = W.groupby('trio').f_dM.rank(pct=True); return W


SW = {s: snp_windows(s) for s in (1000, 2000)}
st = pd.read_csv(f'{SS}/diploshic_sweep_overlap_20261110/results/all_coordinate_states.tsv', sep='\t')
grp = {'gutN': ['north_anc_node672', 'north_der_node968'], 'gutS': ['south_anc_node1145_noSCH', 'south_der_node1194'], 'gutC': ['coast_anc_node997', 'coast_der_node1057']}
out, summ = [], []
for g in G.itertuples():
    d = F[(F.P1 == g.P1) & (F.P2 == g.P2_recipient) & (F.P3 == g.P3_donor)].copy().sort_values(['chrom', 'start0'])
    sb = S5[(S5.P1 == g.P1) & (S5.P2 == g.P2_recipient) & (S5.P3 == g.P3_donor) & (S5.n >= 10)]
    ix = rng.integers(0, len(sb), (NPERM, 10)); nul = np.sort(sb.num.values[ix].sum(1) / sb.den.values[ix].sum(1))
    ok = (d.n_usable >= MIN_USABLE) & np.isfinite(d.f_dM)
    d['tested'] = ok; d['p_perm'] = np.nan
    d.loc[ok, 'p_perm'] = (1 + NPERM - np.searchsorted(nul, d.loc[ok, 'f_dM'].values, side='left')) / (NPERM + 1)
    d['q_BH'] = np.nan; d.loc[ok, 'q_BH'] = bh(d.loc[ok, 'p_perm']); cut = d.loc[ok, 'f_dM'].quantile(.99)
    d['candidate'] = ok & (d.q_BH < .05) & (d.f_dM >= cut) & (d.D > 0) & (d.dxy_P2P3 < d.dxy_P1P3)
    trio = f'{g.P1}_{g.P2_recipient}_{g.P3_donor}'
    for s, W in SW.items():
        w = W[W.trio == trio]; mx, pc = [], []
        for c, s0 in zip(d.chrom, d.start0):
            o = w[(w.chr == c) & (w.windowStart < s0 + 50000) & (w.windowEnd > s0)]
            mx.append(o.f_dM.max() if len(o) else np.nan); pc.append(o.pct.max() if len(o) else np.nan)
        d[f'snp{s}_max_fdM'] = mx; d[f'snp{s}_max_pct'] = pc
    out.append(d)
    summ.append(dict(P1=g.P1, recipient=g.P2_recipient, donor=g.P3_donor, genome_D=g.D, fbranch=g.fb_recipient_bonf, n_windows=len(d), n_tested=int(ok.sum()),
                     n_lt100_usable=int((~ok).sum()), median_usable=float(d.n_usable.median()), n_q05=int((d.q_BH < .05).sum()), n_candidates=int(d.candidate.sum()),
                     cand_also_top5pct_snp1000=int((d.candidate & (d.snp1000_max_pct >= .95)).sum()), cand_also_top5pct_snp2000=int((d.candidate & (d.snp2000_max_pct >= .95)).sum())))
A = pd.concat(out); A.to_csv(f'{R}/results/selected_window_fdM_fixed50kb.tsv.gz', sep='\t', index=False)
C = A[A.candidate].merge(st, on=['chrom', 'start0', 'end0'], how='left')
C['recipient_group_classes'] = [';'.join(f"{x.split('_node')[0]}:{r[x + '_class']}" for x in grp[r['P2']] if isinstance(r.get(x + '_class'), str)) for _, r in C.iterrows()]
C['recipient_hard_or_soft'] = [any(r.get(x + '_class') in ('hard', 'soft') for x in grp[r['P2']]) for _, r in C.iterrows()]
intra = pd.read_csv(f'{SS}/introgression_sweep_windows_20261111/results/potential_introgression_windows_by_window.tsv', sep='\t')
ik = set(zip(intra.chrom, intra.start0)); C['also_within_guttatus_candidate'] = [(c, s) in ik for c, s in zip(C.chrom, C.start0)]
keep = ['chrom', 'start0', 'end0', 'P1', 'P2', 'P3', 'n_usable', 'n_callable', 'D', 'f_d', 'f_dM', 'd_f', 'p_perm', 'q_BH', 'dxy_P2P3', 'dxy_P1P3',
        'snp1000_max_fdM', 'snp1000_max_pct', 'snp2000_max_fdM', 'snp2000_max_pct', 'common_six_group_eligible', 'recipient_group_classes',
        'recipient_hard_or_soft', 'also_within_guttatus_candidate']
C[keep].sort_values(['P2', 'P3', 'chrom', 'start0']).to_csv(f'{R}/results/selected_candidate_windows.tsv', sep='\t', index=False)
S = pd.DataFrame(summ); S.to_csv(f'{R}/results/selected_window_summary.tsv', sep='\t', index=False)
# sweep overlap per recipient (union of donors), circular shift within chromosome
E = []; base = st[st.common_six_group_eligible].sort_values(['chrom', 'start0']).reset_index(drop=True)
for P2 in sorted(set(G.P2_recipient)):
    cw = set(zip(C[C.P2 == P2].chrom, C[C.P2 == P2].start0)); cand = np.array([(c, s) in cw for c, s in zip(base.chrom, base.start0)])
    for gname in grp[P2]:
        lab = base[gname + '_class'].isin(['hard', 'soft']).values; obs = int((lab & cand).sum()); null = np.zeros(10000)
        for ch in base.chrom.unique():
            i = np.where(base.chrom.values == ch)[0]; sh = rng.integers(0, len(i), 10000)
            null += np.array([(np.roll(lab[i], k) & cand[i]).sum() for k in sh])
        E.append(dict(recipient=P2, group=gname, candidate_windows=int(cand.sum()), hard_soft=int(lab.sum()), both=obs, null_mean=round(null.mean(), 2),
                      ratio=round(obs / null.mean(), 3) if null.mean() else np.nan, p_enrich=(1 + (null >= obs).sum()) / 10001, p_deplete=(1 + (null <= obs).sum()) / 10001))
pd.DataFrame(E).to_csv(f'{R}/results/selected_candidate_sweep_overlap.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print(S.round(4).to_string(index=False)); print(pd.DataFrame(E).to_string(index=False))
print(C.groupby('P2').agg(windows=('start0', 'size'), hs=('recipient_hard_or_soft', 'sum'), within=('also_within_guttatus_candidate', 'sum')))
