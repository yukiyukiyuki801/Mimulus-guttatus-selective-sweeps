"""s21 (24 Nov 2026): per-individual nasutus ancestry in South guttatus (step 2).
f4-ratio (Patterson et al. 2012), the individual-level estimator used in Mimulus by Brandvain et al. 2014 (doi:10.1371/journal.pgen.1004410):
    alpha_X = f4(Porch, nasA; X, Coast) / f4(Porch, nasA; nasB, Coast)
with nasutus split into two fixed halves (design/samples_with_halves.tsv: nasutus_h1/h2), X = one South guttatus individual
(frequency = called dosage / 2), Coast guttatus = the non-introgressed guttatus reference (sister clade; f-branch nasutus-Coast ~ 0).
Same merged informative-site VCFs as the Dsuite analysis (dsuite/vcf/Chr_*.vcf.gz). Per site, all reference groups must have >= 1
called individual and the site must be polymorphic among them; X uses only its called sites. Numerator/denominator sums are kept per
1-Mb block for a block-jackknife SE. Arg: chromosome index 1..14 (writes work/f4ratio/Chr_XX.npz); 'combine' -> results table."""
import sys, subprocess, numpy as np, pandas as pd
from pathlib import Path
D = Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113')
BCF = 'bcftools'
S = pd.read_csv(D / 'design/samples_with_halves.tsv', sep='\t')
nasA = S.loc[(S.taxon == 'nasutus') & S.half.str.endswith('h1'), 'sample'].tolist(); nasB = S.loc[(S.taxon == 'nasutus') & S.half.str.endswith('h2'), 'sample'].tolist()
coast = S.loc[S.taxon == 'gutC', 'sample'].tolist(); south = S.loc[S.taxon == 'gutS', 'sample'].tolist(); porch = ['Porch']
W = D / 'work/f4ratio'; W.mkdir(parents=True, exist_ok=True)
arg = sys.argv[1]
if arg != 'combine':
    ch = f'Chr_{int(arg):02d}'; vcf = D / f'dsuite/vcf/{ch}.vcf.gz'
    allv = subprocess.check_output([BCF, 'query', '-l', str(vcf)], text=True).split()
    want = set(porch + nasA + nasB + coast + south); use = [s for s in allv if s in want]  # VCF order = bcftools output order
    grp = {'P': [use.index(s) for s in porch if s in use], 'A': [use.index(s) for s in nasA if s in use],
           'B': [use.index(s) for s in nasB if s in use], 'C': [use.index(s) for s in coast if s in use]}
    xi = [use.index(s) for s in south if s in use]; xs = [use[i] for i in xi]
    open(W / 'samples_used.txt', 'w').write('\n'.join(f'{k}\t{len(v)}' for k, v in grp.items()) + f'\nX\t{len(xi)}\n')
    cmd = f"{BCF} view -s {','.join(use)} -m2 -M2 -v snps {vcf} -Ou | {BCF} query -f '%POS[\\t%GT]\\n'"
    num = {}; den = {}; nsite = {}
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, text=True)
    code = {'0/0': 0, '0|0': 0, '0/1': 1, '0|1': 1, '1|0': 1, '1/1': 2, '1|1': 2}
    for line in p.stdout:
        f = line.rstrip('\n').split('\t'); pos = int(f[0]); g = np.array([code.get(x, -1) for x in f[1:]], np.int8)
        fr = {}
        ok = True
        for k, idx in grp.items():
            v = g[idx]; v = v[v >= 0]
            if not len(v): ok = False; break
            fr[k] = v.mean() / 2
        if not ok or len({round(x, 6) for x in fr.values()}) == 1 and fr['P'] in (0, 1): continue
        b = pos // 1_000_000; a = fr['P'] - fr['A']
        den[b] = den.get(b, 0.) + a * (fr['B'] - fr['C'])
        gx = g[xi]; m = gx >= 0
        contrib = np.where(m, a * (np.where(m, gx, 0) / 2 - fr['C']), 0.)
        if b not in num: num[b] = np.zeros(len(xi)); nsite[b] = np.zeros(len(xi))
        num[b] += contrib; nsite[b] += m
    if p.wait() != 0: raise SystemExit('bcftools failed')
    blocks = sorted(den)
    np.savez(W / f'{ch}.npz', samples=np.array(xs), blocks=np.array(blocks), den=np.array([den[b] for b in blocks]),
             num=np.array([num.get(b, np.zeros(len(xi))) for b in blocks]), nsite=np.array([nsite.get(b, np.zeros(len(xi))) for b in blocks]))
    print(ch, len(blocks), 'blocks')
else:
    Z = [np.load(W / f'Chr_{i:02d}.npz') for i in range(1, 15)]
    xs = Z[0]['samples']; assert all((z['samples'] == xs).all() for z in Z)
    num = np.concatenate([z['num'] for z in Z]); den = np.concatenate([z['den'] for z in Z]); ns = np.concatenate([z['nsite'] for z in Z])
    alpha = num.sum(0) / den.sum(); nb = len(den)
    jk = np.array([(num.sum(0) - num[i]) / (den.sum() - den[i]) for i in range(nb)])
    se = np.sqrt((nb - 1) / nb * ((jk - jk.mean(0)) ** 2).sum(0))
    T = pd.DataFrame(dict(sample=xs, nasutus_f4_ratio=alpha, jackknife_se=se, z=alpha / se, sites_used=ns.sum(0).astype(int), blocks=nb))
    pm = dict(l.split()[:2] for l in open('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv') if l.strip())
    T['focal_group'] = T['sample'].map(pm).fillna('other_South')
    T.to_csv(D / 'results/s21_individual_nasutus_f4ratio.tsv', sep='\t', index=False)
    print(T.groupby('focal_group').nasutus_f4_ratio.describe().round(4))
