"""s23 (24 Nov 2026): ancestry_HMM inputs for dating nasutus introgression into South guttatus (step 3).
Tool: ancestry_HMM (Corbett-Detig & Nielsen 2017, PLoS Genet 13:e1006529), author code github.com/russcd/Ancestry_HMM at
2e0326806136348495863fe11a4d53efce99eec5. Reference panel 0 = Coast guttatus (gutC; no nasutus signal by f-branch), panel 1 = nasutus
(excluding laciniatus). Admixed samples = South guttatus individuals in one set (South der / South anc focal groups / other South),
genotype mode (-g): each sample contributes counts of allele A and a from its called genotype (0 0 if missing).
Markers: biallelic SNPs in the merged informative-site VCFs (same as Dsuite), both references with >= 10 called individuals,
|freq(gutC) - freq(nasutus)| >= 0.5 (ancestry-informative), thinned to at most one per 1,000 bp (first passing site), genetic distance
from the project's constant 4 cM/Mb working map (4e-8 Morgan per bp). Arg: set name; writes work/ahmm/<set>/input.tsv and samples.tsv."""
import sys, subprocess, numpy as np, pandas as pd
from pathlib import Path
D = Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113')
setname = sys.argv[1]
S = pd.read_csv(D / 'design/samples.tsv', sep='\t')
pm = dict(l.split()[:2] for l in open('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv') if l.strip())
south = S.loc[S.taxon == 'gutS', 'sample'].tolist()
grp = {'South_der': [s for s in south if pm.get(s) == 'south_der_node1194'], 'South_anc': [s for s in south if pm.get(s) == 'south_anc_node1145_noSCH'],
       'South_other': [s for s in south if pm.get(s) not in ('south_der_node1194', 'south_anc_node1145_noSCH')]}
adm = grp[setname]; ref0 = S.loc[S.taxon == 'gutC', 'sample'].tolist(); ref1 = S.loc[S.taxon == 'nasutus', 'sample'].tolist()
W = D / f'work/ahmm/{setname}'; W.mkdir(parents=True, exist_ok=True)
code = {'0/0': 0, '0|0': 0, '0/1': 1, '0|1': 1, '1|0': 1, '1/1': 2, '1|1': 2}
out = open(W / 'input.tsv', 'w'); n = 0; used = None
for i in range(1, 15):
    ch = f'Chr_{i:02d}'; vcf = D / f'dsuite/vcf/{ch}.vcf.gz'
    allv = subprocess.check_output(['bcftools', 'query', '-l', str(vcf)], text=True).split()
    want = set(ref0 + ref1 + adm); use = [s for s in allv if s in want]
    i0 = [k for k, s in enumerate(use) if s in set(ref0)]; i1 = [k for k, s in enumerate(use) if s in set(ref1)]; ia = [k for k, s in enumerate(use) if s in set(adm)]
    if used is None: used = [use[k] for k in ia]
    assert [use[k] for k in ia] == used
    p = subprocess.Popen(f"bcftools view -s {','.join(use)} -m2 -M2 -v snps {vcf} -Ou | bcftools query -f '%POS[\\t%GT]\\n'", shell=True, stdout=subprocess.PIPE, text=True)
    last = -10 ** 9
    for line in p.stdout:
        f = line.rstrip('\n').split('\t'); pos = int(f[0])
        if pos - last < 1000: continue
        g = np.array([code.get(x, -1) for x in f[1:]])
        a0, a1 = g[i0], g[i1]; a0, a1 = a0[a0 >= 0], a1[a1 >= 0]
        if len(a0) < 10 or len(a1) < 10: continue
        f0, f1 = a0.mean() / 2, a1.mean() / 2
        if abs(f0 - f1) < .5: continue
        ga = g[ia]
        # allele A = REF (count 2 - dosage), allele a = ALT (dosage)
        cols = [ch, str(pos), str(int((2 - a0).sum())), str(int(a0.sum())), str(int((2 - a1).sum())), str(int(a1.sum())),
                f'{(pos - last) * 4e-8 if last > 0 else 0:.8g}']
        cols += [f'{2 - x} {x}'.replace(' ', '\t') if x >= 0 else '0\t0' for x in ga]
        out.write('\t'.join(cols) + '\n'); last = pos; n += 1
    p.wait(); last = -10 ** 9
out.close()
open(W / 'samples.tsv', 'w').write(''.join(f'{s}\t2\n' for s in used))
print(setname, 'markers', n, 'samples', len(used))
