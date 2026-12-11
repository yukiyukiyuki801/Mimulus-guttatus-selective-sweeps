#!/usr/bin/env python3
"""local genealogies that INCLUDE the donor species for nasutus -> South candidate windows.
Samples: all 229 South guttatus (iqtree_three_clade), all 51 nasutus and 6 laciniatus, 30 random Coast guttatus (seed 20261114),
Porch. Region: core SNP +- 300 kb from the species-level merged VCF (genotype DP>=3, SNPable, strict site rules).
Phasing: Beagle 5.4 (29Oct24), default constant map, missing genotypes imputed (phase/imputation uncertainty not modelled).
Relate v1.2.4 on the region: haplotypes polarised so 0 = Porch allele (Porch removed), constant 4 cM/Mb map, mu 1.5e-8,
haploid N = 820,430 (South FSC SC_N3 NROOT), as in the South Relate extension. Tree at the core SNP via AncToNewick.
Promising pattern for introgression: South (especially South-derived) haplotypes carrying the nasutus-like core allele cluster
inside nasutus diversity while other South haplotypes do not."""
import os, subprocess, sys, numpy as np, pandas as pd
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113'
B = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4'; W = f'{R}/work/species_genealogy'
REL = f'{B}/tools/relate/relate_v1.2.4_x86_64_static/bin'; BEAGLE = f'{B}/argscape_test_chr1/tools/beagle.29Oct24.c8e.jar'
chrom, core = sys.argv[1], int(sys.argv[2]); tag = f'{chrom}_{core}'; o = f'{W}/{tag}'
run = lambda c: subprocess.run(['bash', '-lc', c], capture_output=True, text=True)
sets = pd.read_csv(f'{R}/dsuite/sets/main_SETS.txt', sep='\t', header=None, names=['s', 't'])
pm = pd.read_csv(f'{B}/selection_scans/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv', sep='\t', header=None, names=['s', 'g']).set_index('s').g
rng = np.random.default_rng(20261114)
south = list(sets.s[sets.t == 'gutS']); nas = list(sets.s[sets.t.isin(['nasutus', 'laciniatus'])]); coast = list(rng.choice(sets.s[sets.t == 'gutC'], 30, replace=False))
samples = south + nas + coast + ['Porch']; open(f'{o}.samples', 'w').write('\n'.join(samples) + '\n')
a, b = max(1, core - 300000), core + 300000
r = run(f"module load BCFtools/1.21-GCC-12.2.0; bcftools view -r {chrom}:{a}-{b} -S {o}.samples -m2 -M2 -v snps -Oz -o {o}.in.vcf.gz {R}/dsuite/vcf/{chrom}.vcf.gz && bcftools index -f {o}.in.vcf.gz")
r = run(f"module load Java/11.0.16; java -Xmx8g -jar {BEAGLE} gt={o}.in.vcf.gz out={o}.phased nthreads=4 seed=20261114")
assert os.path.exists(f'{o}.phased.vcf.gz'), r.stderr[-2000:]
q = run(f"module load BCFtools/1.21-GCC-12.2.0; bcftools query -l {o}.phased.vcf.gz").stdout.split()
txt = run(f"module load BCFtools/1.21-GCC-12.2.0; bcftools query -f '%POS\\t%REF\\t%ALT[\\t%GT]\\n' {o}.phased.vcf.gz").stdout.splitlines()
pi = q.index('Porch'); keep = [i for i in range(len(q)) if i != pi]
pos, ref, alt, H = [], [], [], []
for l in txt:
    f = l.split('\t'); g = f[3:]; pg = g[pi].replace('/', '|').split('|')
    if pg[0] != pg[1] or pg[0] not in '01': continue
    hap = np.array([int(x) for i in keep for x in g[i].split('|')])
    if pg[0] == '1': hap = 1 - hap; f[1], f[2] = f[2], f[1]
    if hap.min() == hap.max(): continue
    pos.append(int(f[0])); ref.append(f[1]); alt.append(f[2]); H.append(hap)
H = np.array(H); names = [q[i] for i in keep]
with open(f'{o}.haps', 'w') as fh:
    for p_, r_, a_, h in zip(pos, ref, alt, H): fh.write(f"1 snp{p_} {p_} {r_} {a_} " + ' '.join(map(str, h)) + '\n')
with open(f'{o}.sample', 'w') as fh:
    fh.write('ID_1 ID_2 missing\n0 0 0\n'); [fh.write(f'{n} {n} 0\n') for n in names]
with open(f'{o}.map', 'w') as fh:
    fh.write('pos COMBINED_rate Genetic_Map\n'); [fh.write(f'{p_} 4 {(p_ - pos[0]) * 4e-6:.6f}\n') for p_ in pos]
os.chdir(W)
r = run(f"{REL}/Relate --mode All --haps {o}.haps --sample {o}.sample --map {o}.map -m 1.5e-8 -N 820430 -o {tag} --seed 20261114")
assert os.path.exists(f'{W}/{tag}.anc'), r.stdout[-2000:] + r.stderr[-2000:]
coreuse = core if core in pos else pos[int(np.argmin(np.abs(np.array(pos) - core)))]
run(f"{REL}/RelateExtract --mode AncToNewick --anc {tag}.anc --mut {tag}.mut --first_bp {coreuse} --last_bp {coreuse} -o {tag}.tree")
ci = pos.index(coreuse)
def grp(n):
    t = sets.set_index('s').t.get(n)
    if t == 'gutS': return {'south_anc_node1145_noSCH': 'South anc', 'south_der_node1194': 'South der'}.get(pm.get(n), 'South other')
    return {'nasutus': 'nasutus', 'laciniatus': 'laciniatus', 'gutC': 'Coast'}.get(t, t)
tips = pd.DataFrame(dict(tip=np.arange(H.shape[1]), sample=np.repeat(names, 2), taxon=[grp(n) for n in np.repeat(names, 2)], core_derived=H[ci]))
tips.to_csv(f'{o}.tips.tsv', sep='\t', index=False)
print(tag, 'SNPs', len(pos), 'core', coreuse, tips.groupby('taxon').core_derived.mean().round(2).to_dict())
