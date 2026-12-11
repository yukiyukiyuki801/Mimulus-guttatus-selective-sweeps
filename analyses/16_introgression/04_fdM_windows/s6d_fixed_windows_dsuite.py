#!/usr/bin/env python3
"""Fixed 50-kb (diPloSHIC grid) D, f_d, f_dM, d_f with Dsuite Dinvestigate's exact per-site
rules (D.cpp, Dsuite a547f99): derived allele = minor allele in the Outgroup; a trio is skipped at a site if any trio member
or the Outgroup has no called allele; only trio-variable sites contribute (not all 0 / all 1); ABBA, BABA, f_d and f_dM
denominators and d_f exactly as in the source. Fixed windows sum every contributing site in [start0, start0+50000).
Parity: Dsuite's rolling SNP-count windows are replayed from the same per-site values (including its carrying of
denominators from non-usable sites to the next usable site) and compared with the native Dinvestigate output.
Also stores per-5-kb sums for the block-permutation null and dxy sums (callable-site denominators come from s4)."""
import gzip, os, subprocess, sys, numpy as np, pandas as pd
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113'
CHR = sys.argv[1]; WIN, SUB = 50000, 5000
SETSFILE = sys.argv[4] if len(sys.argv) > 4 else 'main_SETS.txt'
sets = pd.read_csv(f'{R}/dsuite/sets/{SETSFILE}', sep='\t', header=None, names=['s', 't'])
TRIOFILE = sys.argv[2] if len(sys.argv) > 2 else 'dinvestigate_window_sizes.tsv'; TAG = sys.argv[3] if len(sys.argv) > 3 else ''
trios = pd.read_csv(f'{R}/dsuite/sets/{TRIOFILE}', sep='\t')
vcf = f'{R}/dsuite/vcf/{CHR}.vcf.gz'
names = subprocess.run(['bash', '-lc', f'module load BCFtools/1.21-GCC-12.2.0; bcftools query -l {vcf}'], capture_output=True, text=True).stdout.split()
tax = dict(zip(sets.s, sets.t)); taxa = sorted(set(sets.t) - {'xxx'})
col = {t: np.array([i for i, n in enumerate(names) if tax.get(n) == t]) for t in taxa}
p = subprocess.Popen(['bash', '-lc', f"module load BCFtools/1.21-GCC-12.2.0; bcftools query -f '%POS\\t%REF\\t%ALT[\\t%GT]\\n' {vcf}"], stdout=subprocess.PIPE, text=True)
POS, ALT, N = [], {t: [] for t in taxa}, {t: [] for t in taxa}
buf = []


def flush(buf):
    pos = np.array([int(l.split('\t', 1)[0]) for l in buf])
    g = np.array([l.rstrip('\n').split('\t')[3:] for l in buf])
    a0 = np.char.str_len(g) >= 3
    c0 = np.where(a0, np.vectorize(lambda s: s[0])(g), '.'); c1 = np.where(a0, np.vectorize(lambda s: s[2] if len(s) > 2 else '.')(g), '.')
    alt = (c0 == '1').astype(np.int32) + (c1 == '1'); called = (c0 == '0').astype(np.int32) + (c0 == '1') + (c1 == '0') + (c1 == '1')
    POS.append(pos)
    for t in taxa: ALT[t].append(alt[:, col[t]].sum(1)); N[t].append(called[:, col[t]].sum(1))


for line in p.stdout:
    buf.append(line)
    if len(buf) == 50000: flush(buf); buf = []
if buf: flush(buf)
pos = np.concatenate(POS); A = {t: np.concatenate(ALT[t]) for t in taxa}; Nn = {t: np.concatenate(N[t]) for t in taxa}
ok_out = Nn['Outgroup'] > 0; flip = ok_out & (A['Outgroup'] / np.maximum(Nn['Outgroup'], 1) >= 0.5)
daf = {}
for t in taxa:
    f = np.where(Nn[t] > 0, A[t] / np.maximum(Nn[t], 1), np.nan); daf[t] = np.where(flip, 1 - f, f)
pO = daf['Outgroup']
win = (pos - 1) // WIN * WIN; sub = (pos - 1) // SUB * SUB
fixed, subs, parity = [], [], []
for r in trios.itertuples():
    p1, p2, p3 = daf[r.P1], daf[r.P2], daf[r.P3]
    use = ok_out & ~np.isnan(p1) & ~np.isnan(p2) & ~np.isnan(p3) & ~((p1 == 0) & (p2 == 0) & (p3 == 0)) & ~((p1 == 1) & (p2 == 1) & (p3 == 1))
    q1, q2, q3, qO = p1[use], p2[use], p3[use], pO[use]; ps = pos[use]
    abba = (1 - q1) * q2 * q3 * (1 - qO); baba = q1 * (1 - q2) * q3 * (1 - qO)
    fd = np.where(q2 > q3, (1 - q1) * q2 * q2 * (1 - qO) - q1 * (1 - q2) * q2 * (1 - qO), (1 - q1) * q3 * q3 * (1 - qO) - q1 * (1 - q3) * q3 * (1 - qO))
    fdm = np.where(q1 <= q2, np.where(q2 > q3, (1 - q1) * q2 * q2 * (1 - qO) - q1 * (1 - q2) * q2 * (1 - qO), (1 - q1) * q3 * q3 * (1 - qO) - q1 * (1 - q3) * q3 * (1 - qO)),
                   np.where(q1 > q3, -((1 - q1) * q2 * q1 * (1 - qO) - (q1 * (1 - q2) * q1) * (1 - qO)), -((1 - q3) * q2 * q3 * (1 - qO) - (q3 * (1 - q2) * q3) * (1 - qO))))
    d13 = q1 + q3 - 2 * q1 * q3; d23 = q2 + q3 - 2 * q2 * q3; dfn = q2 * d13 - q1 * d23; dfd = q2 * d13 + q1 * d23
    # dxy over ALL merged sites with both taxa called (invariant callable sites add 0; denominators from s4)
    ok23 = ~np.isnan(p2) & ~np.isnan(p3); ok13 = ~np.isnan(p1) & ~np.isnan(p3)
    d23all = np.where(ok23, p2 * (1 - p3) + p3 * (1 - p2), 0); d13all = np.where(ok13, p1 * (1 - p3) + p3 * (1 - p1), 0)
    D = pd.DataFrame(dict(w=win[use], abba=abba, baba=baba, fd=fd, fdm=fdm, dfn=dfn, dfd=dfd, n=1, usable=(abba + baba) != 0))
    g = D.groupby('w').sum()
    dx = pd.DataFrame(dict(w=win, d23=d23all, d13=d13all)).groupby('w').sum()
    g = g.join(dx, how='outer').fillna(0)
    for ws, x in g.iterrows():
        fixed.append(dict(chrom=CHR, start0=int(ws), end0=int(ws) + WIN, P1=r.P1, P2=r.P2, P3=r.P3, n_trio_sites=int(x.n), n_usable=int(x.usable),
                          ABBA=x.abba, BABA=x.baba, fd_den=x.fd, fdM_den=x.fdm, df_num=x.dfn, df_den=x.dfd, dxy23_sum=x.d23, dxy13_sum=x.d13))
    h = pd.DataFrame(dict(s=sub[use], num=abba - baba, den=fdm, n=1)).groupby('s').sum().reset_index()
    subs.append(h.assign(P1=r.P1, P2=r.P2, P3=r.P3, chrom=CHR))
    # parity: replay Dsuite rolling windows
    size, step = int(r.window_snps), int(r.step)
    fdc = np.cumsum(fd); fdmc = np.cumsum(fdm); u = np.where((abba + baba) != 0)[0]
    carry_fd = np.diff(np.r_[0, fdc[u]]); carry_fdm = np.diff(np.r_[0, fdmc[u]])
    ua, ub, ufn, ufd = abba[u], baba[u], dfn[u], dfd[u]; up = ps[u]; out = []
    for k in range(size + 1, len(u) + 1):
        if k % step: continue
        sl = slice(k - size, k); st, en = up[k - size], up[k - 1]
        if en - st <= 0: continue
        num = ua[sl].sum() - ub[sl].sum()
        out.append((st, en, num / (ua[sl].sum() + ub[sl].sum()), num / carry_fd[sl].sum(), num / carry_fdm[sl].sum(), ufn[sl].sum() / ufd[sl].sum()))
    fn = f'{R}/dsuite/out/dinvestigate/{CHR}/{r.P1}_{r.P2}_{r.P3}_localFstats__{size}_{step}.txt'
    if os.path.exists(fn):
        nat = pd.read_csv(fn, sep='\t'); mine = pd.DataFrame(out, columns=['windowStart', 'windowEnd', 'D', 'f_d', 'f_dM', 'd_f'])
        same_n = len(nat) == len(mine); m = nat.merge(mine, on=['windowStart', 'windowEnd'], suffixes=('_nat', '_py'))
        mx = {s: float(np.nanmax(np.abs(m[f'{s}_nat'] - m[f'{s}_py']))) if len(m) else np.nan for s in ['D', 'f_d', 'f_dM', 'd_f']}
        parity.append(dict(chrom=CHR, P1=r.P1, P2=r.P2, P3=r.P3, n_native=len(nat), n_python=len(mine), n_matched_coords=len(m), same_count=same_n, **{f'maxabs_{k}': v for k, v in mx.items()}))
pd.DataFrame(fixed).to_csv(f'{R}/dsuite/fixed50kb/{CHR}{TAG}.fixed50kb.tsv.gz', sep='\t', index=False)
pd.concat(subs).to_csv(f'{R}/dsuite/fixed50kb/{CHR}{TAG}.sub5kb.tsv.gz', sep='\t', index=False)
P = pd.DataFrame(parity); P.to_csv(f'{R}/dsuite/fixed50kb/{CHR}{TAG}.parity.tsv', sep='\t', index=False)
print(CHR, 'sites', len(pos), 'parity rows', len(P)); print(P.round(8).to_string(index=False) if len(P) else 'no native files yet')
