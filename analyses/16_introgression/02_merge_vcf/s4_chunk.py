#!/usr/bin/env python3
"""species-level introgression. Step 4: one 1-Mb chunk.
Extract per-taxon allele counts from the Hutchinson unfiltered all-sites VCF and the Coughlan-lab all-sites VCF (s3),
apply site rules, inner-join on position, polarize by Porch, and save derived-allele frequencies.
Site rules
  both datasets: SNPable k80 bases only; genotype DP<3 -> missing; record invariant or biallelic SNP after trimming
                 unobserved ALTs; same REF; if both SNP, same ALT (else dropped as multiallelic)
  Hutchinson:    SNP QUAL>=30 (invariants have no QUAL rule, as the upstream corrected filter); mean depth INFO/DP/943 in [5,20]
  lab:           per-genotype DP>=3/GQ>=20 already applied upstream; mean depth INFO/DP/335 within 0.5x-2x of the chunk median
  taxa:          every main taxon >=50% of chromosomes called (and >=2); Porch called homozygous (AN=2, AC 0 or 2)
  controls:      ctlHut/ctlLab (same 71 guttatus individuals called by each pipeline) need >=50% called, else NaN
Outputs work/chunks/<chunk>.npz: pos, P (derived freq, informative sites), taxa, window counts of callable sites."""
import os, subprocess, sys, numpy as np, pandas as pd
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113'
chunk, region = sys.argv[1], sys.argv[2]
OUT = f'{R}/work/chunks/{chunk}.npz'; TMP = os.environ.get('TMPDIR', f'{R}/work/tmp')
MAIN = ['gutN', 'gutS', 'gutC', 'nasutus', 'laciniatus', 'glaucescens', 'corallinus', 'northern_decorus', 'southern_decorus',
        'tilingii', 'caespitosa', 'minor']
CTL = ['ctlHut', 'ctlLab']; NSRC = {'hutchinson': 943, 'lab': 335}
S = pd.read_csv(f'{R}/design/samples.tsv', sep='\t'); n2 = (S.groupby('taxon').size() * 2).to_dict()
procs = {d: subprocess.Popen([f'{R}/software/s3_extract_counts.sh', d, region, f'{TMP}/{chunk}.{d}.tsv.gz']) for d in NSRC}
for d, p in procs.items():
    if p.wait() != 0: sys.exit(f'extraction failed {d}')


def load(d):
    x = pd.read_csv(f'{TMP}/{chunk}.{d}.tsv.gz', sep='\t', na_values=['.'], low_memory=False)
    x = x.drop_duplicates('pos', keep=False)  # any duplicated position (overlapping records) removed
    snp = x.alt.notna(); md = x.info_dp / NSRC[d]
    if d == 'hutchinson': keep = (~snp | (x.qual >= 30)) & md.between(5, 20)
    else: med = md.median(); keep = md.between(0.5 * med, 2 * med)
    x = x[keep & x.ref.isin(list('ACGT')) & (~snp | x.alt.isin(list('ACGT')))]
    ac = [c for c in x.columns if c.startswith('AC_')]; x[ac] = x[ac].fillna(0)
    return x.set_index('pos'), int(len(keep)), int(keep.sum())


H, nH0, nH1 = load('hutchinson'); L, nL0, nL1 = load('lab')
J = H.join(L, how='inner', lsuffix='_H', rsuffix='_L')
alt = J.alt_H.where(J.alt_H.notna(), J.alt_L)
ok = (J.ref_H == J.ref_L) & (J.alt_H.isna() | J.alt_L.isna() | (J.alt_H == J.alt_L))
J = J[ok]; alt = alt[ok]


def cnt(g):
    an = sum(J[c] for c in (f'AN_{g}', f'AN_{g}_H', f'AN_{g}_L') if c in J.columns)
    ac = sum(J[c] for c in (f'AC_{g}', f'AC_{g}_H', f'AC_{g}_L') if c in J.columns)
    return an.astype(float), ac.astype(float)


anO, acO = cnt('Porch'); keep = (anO == 2) & acO.isin([0, 2])
for t in MAIN:
    an, _ = cnt(t); keep &= an >= max(2, 0.5 * n2[t])
J = J[keep]; anc_alt = (cnt('Porch')[1] == 2).values
taxa, cols = [], []
for t in MAIN + CTL:
    for g in (t, f'{t}_h1', f'{t}_h2'):
        an, ac = cnt(g); f = (ac / an.replace(0, np.nan)).values
        f = np.where(anc_alt, 1 - f, f)
        if t in CTL and g == t: f = np.where(an.values >= 0.5 * n2[t], f, np.nan)
        taxa.append(g); cols.append(f)
P = np.column_stack(cols).astype(np.float32); pos = J.index.values.astype(np.int64)
m = np.array([taxa.index(t) for t in MAIN]); Pm = P[:, m]
inf = ~((Pm == 0).all(1) | (Pm == 1).all(1))  # informative for main taxa
inf_ctl = np.nan_to_num(P[:, [taxa.index('ctlHut'), taxa.index('ctlLab')]]).sum(1) > 0
sel = inf | inf_ctl
win = (pos - 1) // 50000; uw, wc = np.unique(win, return_counts=True)
np.savez_compressed(OUT, pos=pos[sel], P=P[sel], taxa=np.array(taxa), win_start0=uw * 50000, win_callable=wc,
                    n_hut_records=nH0, n_hut_pass=nH1, n_lab_records=nL0, n_lab_pass=nL1, n_joined=int(ok.size), n_allele_ok=int(ok.sum()),
                    n_callable=int(len(pos)), n_informative=int(sel.sum()), n_derived_alt=int(anc_alt.sum()))
for d in NSRC: os.remove(f'{TMP}/{chunk}.{d}.tsv.gz')
print(chunk, region, 'hut', nH0, nH1, 'lab', nL0, nL1, 'joined', ok.size, 'callable', len(pos), 'informative', sel.sum())
