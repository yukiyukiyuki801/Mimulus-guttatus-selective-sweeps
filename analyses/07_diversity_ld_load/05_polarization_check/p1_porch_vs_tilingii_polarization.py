#!/usr/bin/env python3
"""P1 (16 Nov 2026): consistency of ancestral-state calls from Porch (M. glabratus, polarisation)
vs M. tilingii (6 tree-checked tilingii samples: ICE10, LVR, SAB1, SAB19, SOP12, A25). Read-only comparison; no analysis redone.
SNPs: every polarised SNP of the Relate pair inputs (north/coast/south; Porch ancestral = ALT if flip else REF; derived
frequencies from original calls). Tilingii genotypes from the merged species VCFs (species_level_introgression_20261113/
dsuite/vcf, informative sites; absent site = no tilingii information). Tilingii state: called alleles of tilingii individuals
(>=2 individuals called); 'monomorphic' if all called alleles identical. Categories: agree, disagree, tilingii_polymorphic,
tilingii_missing (<2 called / site absent), tilingii_other_allele. Porch genotype in the merged VCF is checked against .
Args: pair chrom."""
import glob, subprocess, sys, numpy as np, pandas as pd
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
W = f'{SS}/hardsoft_colonization_hypotheses_20261112'
SRC = {'north': f'{SS}/relate_north_current_windows_20261107/inputs', 'coast': f'{SS}/relate_coast_south_extension_20261110/coast/inputs',
       'south': f'{SS}/relate_coast_south_extension_20261110/south/inputs'}
TIL = ['ICE10_abra2.bam', 'LVR_abra2.bam', 'SAB1_abra2.bam', 'SAB19_abra2.bam', 'SOP12_abra2.bam', 'A25']
pair, ch = sys.argv[1], sys.argv[2]
parts = []
for f in sorted(glob.glob(f'{SRC[pair]}/{ch}/block_*.npz')):
    with np.load(f) as z: parts.append({k: z[k] for k in ['positions', 'REF', 'ALT', 'flip', 'freq_anc', 'freq_der', 'called_anc', 'called_der']})
z = {k: np.concatenate([q[k] for q in parts]) for k in parts[0]}
D = pd.DataFrame(dict(pos1=z['positions'].astype(int) + 1, REF=z['REF'], ALT=z['ALT'], flip=z['flip'], fa=z['freq_anc'], fd=z['freq_der'],
                      na=z['called_anc'], nd=z['called_der']))
D['porch_anc'] = np.where(D.flip, D.ALT, D.REF); D['porch_der'] = np.where(D.flip, D.REF, D.ALT)
D['der_freq_pooled'] = (D.fa * D.na + D.fd * D.nd) / (D.na + D.nd)
tf = f'{W}/work/p1/{pair}_{ch}.pos'; D[['pos1']].assign(c=ch)[['c', 'pos1']].to_csv(tf, sep='\t', header=False, index=False)
V = f'{SS}/species_level_introgression_20261113/dsuite/vcf/{ch}.vcf.gz'
out = subprocess.run(['bash', '-lc', f"module load BCFtools/1.21-GCC-12.2.0; bcftools view -T {tf} -s {','.join(TIL + ['Porch'])} -m2 -M2 -v snps {V} | "
                      f"bcftools query -f '%POS\\t%REF\\t%ALT[\\t%GT]\\n'"], capture_output=True, text=True, check=True).stdout
rows = {}
for l in out.splitlines():
    f = l.split('\t'); al = [f[1], f[2]]; tg = f[3:9]; pg = f[9]
    calls = [al[int(a)] for g in tg if '.' not in g for a in g.replace('|', '/').split('/')]
    pc = [al[int(a)] for a in pg.replace('|', '/').split('/')] if '.' not in pg else []
    rows[int(f[0])] = (calls, f[1], f[2], pc)
cat, tstate, nind, pmatch = [], [], [], []
for p, ra, aa, pa in zip(D.pos1, D.porch_anc, D.porch_der, D.REF):
    r = rows.get(p)
    if r is None: cat.append('tilingii_missing'); tstate.append(''); nind.append(0); pmatch.append(''); continue
    calls, vr, va, pc = r; n = len(calls) // 2; nind.append(n)
    pmatch.append('' if not pc else ('match' if set(pc) == {ra} else ('het' if len(set(pc)) > 1 else 'mismatch')))
    if n < 2: cat.append('tilingii_missing'); tstate.append(''); continue
    s = set(calls)
    if not s <= {ra, aa}: cat.append('tilingii_other_allele'); tstate.append(''.join(sorted(s))); continue
    if len(s) > 1: cat.append('tilingii_polymorphic'); tstate.append('poly'); continue
    t = calls[0]; tstate.append(t); cat.append('agree' if t == ra else 'disagree')
D['category'] = cat; D['tilingii_state'] = tstate; D['tilingii_n_called'] = nind; D['porch_merged_check'] = pmatch
D['chrom'] = ch; D['pair'] = pair
D.drop(columns=['flip']).to_csv(f'{W}/work/p1/{pair}_{ch}.tsv.gz', sep='\t', index=False)
print(pair, ch, len(D), D.category.value_counts().to_dict())
