#!/usr/bin/env python3
"""P2 (16 Nov 2026): est-sfs polarisation with Porch only (A) and tilingii + Porch (B), following the
user's existing est-sfs pipeline (scripts/348_prepare_estsfs_inputs.py, 350_run_estsfs_six_focal_by_chr_tier.sbatch):
ingroup = all six-focal samples pooled (final_six_focal_groups.popmap.tsv), SNPable-filtered variant VCF, biallelic ACGT SNPs,
>= 2 called alleles, sites split by number of called ingroup alleles (est-sfs needs a constant ingroup size); Porch state from the
same Porch all-sites VCF (homozygous only, REF/ALT must match); est-sfs 2.04, model 2, nrandom 10.
Extension (B only): tilingii added as the CLOSER outgroup (outgroup 1; Porch = outgroup 2). Tilingii = the 6 tree-checked
samples (ICE10, LVR, SAB1, SAB19, SOP12, A25) from the merged species VCF; one allele per site (est-sfs uses a single outgroup copy):
the shared allele when called tilingii alleles are monomorphic, otherwise one called allele drawn at random (seeded); missing if
none called or site absent. All SNPs are included (not only coding sites). Arg: chrom."""
import csv, gzip, subprocess, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
ROOT = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4'
W = f'{ROOT}/selection_scans/hardsoft_colonization_hypotheses_20261112'
B = ['A', 'C', 'G', 'T']
ch = sys.argv[1]
VCF = f'{ROOT}/selection_scans/ld_decay_six_focal_poplddecay_snpable_filtered/vcf/by_chr/six_focal.{ch}.variant_only.no_maf.snpable_filtered.vcf.gz'
POR = f'{ROOT}/genetic_load_six_focal/sift4g_six_focal_uniref100/outgroup/Porch.{ch}.allSites.vcf.gz'
TILV = f'{ROOT}/selection_scans/species_level_introgression_20261113/dsuite/vcf/{ch}.vcf.gz'
POP = f'{ROOT}/selection_scans/six_focal_groups/samples/final_six_focal_groups.popmap.tsv'
TIL = ['ICE10_abra2.bam', 'LVR_abra2.bam', 'SAB1_abra2.bam', 'SAB19_abra2.bam', 'SOP12_abra2.bam', 'A25']
rng = np.random.default_rng(20261116 + int(ch[-2:]))
run = lambda c: subprocess.run(['bash', '-lc', 'module load BCFtools/1.21-GCC-12.2.0; ' + c], capture_output=True, text=True, check=True).stdout
focal = {l.split('\t')[0] for l in open(POP) if l.strip() and l.split('\t')[0].lower() != 'sample'}
# ingroup SNPs
smp = run(f'bcftools query -l {VCF}').split(); idx = [i for i, s in enumerate(smp) if s in focal]
sites = []
for l in run(f"bcftools view -m2 -M2 -v snps {VCF} | bcftools query -f '%POS\\t%REF\\t%ALT[\\t%GT]\\n'").splitlines():
    f = l.split('\t'); ref, alt = f[1].upper(), f[2].upper()
    if ref not in B or alt not in B: continue
    c = {b: 0 for b in B}
    for i in idx:
        g = f[3 + i].replace('|', '/')
        if g in ('./.', '.') or '.' in g: continue
        for a in g.split('/'):
            if a in ('0', '1'): c[alt if a == '1' else ref] += 1
    n = sum(c.values())
    if n >= 2: sites.append((int(f[0]), ref, alt, c, n))
pos = {s[0] for s in sites}
pf = f'{W}/work/p2/{ch}.pos'; open(pf, 'w').write(''.join(f'{ch}\t{p}\n' for p in sorted(pos)))
# Porch (homozygous only; REF/ALT must match, as in script 348)
por = {}
for l in run(f"bcftools view -T {pf} -s Porch {POR} | bcftools query -f '%POS\\t%REF\\t%ALT\\t[%GT]\\n'").splitlines():
    p, r, a, g = l.split('\t'); g = g.replace('|', '/')
    if g == '0/0': por[int(p)] = (r.upper(), a.upper(), r.upper())
    elif g == '1/1' and len(a) == 1: por[int(p)] = (r.upper(), a.upper(), a.upper())
# tilingii
til = {}
for l in run(f"bcftools view -T {pf} -s {','.join(TIL)} {TILV} | bcftools query -f '%POS\\t%REF\\t%ALT[\\t%GT]\\n'").splitlines():
    f = l.split('\t'); al = [f[1].upper()] + f[2].upper().split(',')
    calls = [al[int(a)] for g in f[3:] if '.' not in g for a in g.replace('|', '/').split('/')]
    if calls: til[int(f[0])] = calls
out = {}; side = {}; nby = defaultdict(int)
for p, ref, alt, c, n in sites:
    o_p = {b: 0 for b in B}; pb = 'missing'
    q = por.get(p)
    if q and q[0] == ref and (q[1] == alt or q[2] == ref) and q[2] in (ref, alt): o_p[q[2]] = 1; pb = q[2]
    o_t = {b: 0 for b in B}; tb = 'missing'; tc = til.get(p)
    if tc:
        s = set(tc); pick = tc[0] if len(s) == 1 else tc[int(rng.integers(len(tc)))]
        if pick in B: o_t[pick] = 1; tb = pick + ('' if len(s) == 1 else '*')
    if n not in out:
        out[n] = (open(f'{W}/work/p2/{ch}.n{n}.A.txt', 'w'), open(f'{W}/work/p2/{ch}.n{n}.B.txt', 'w'))
        side[n] = open(f'{W}/work/p2/{ch}.n{n}.sites.tsv', 'w'); side[n].write('local_site\tpos\tref\talt\tmajor\tminor\tn\tporch\ttilingii\n')
    cs = lambda d: ','.join(str(d[b]) for b in B)
    out[n][0].write(f'{cs(c)}\t{cs(o_p)}\n'); out[n][1].write(f'{cs(c)}\t{cs(o_t)}\t{cs(o_p)}\n')
    srt = sorted(B, key=lambda b: (-c[b], B.index(b))); major = srt[0]; minor = next((b for b in srt[1:] if c[b] > 0), srt[1])
    nby[n] += 1; side[n].write(f'{nby[n]}\t{p}\t{ref}\t{alt}\t{major}\t{minor}\t{n}\t{pb}\t{tb}\n')
for a, b in out.values(): a.close(); b.close()
for s in side.values(): s.close()
print(ch, len(sites), 'sites;', len(out), 'n-strata; porch', sum(1 for p in pos if p in por), 'tilingii', sum(1 for p in pos if p in til))
