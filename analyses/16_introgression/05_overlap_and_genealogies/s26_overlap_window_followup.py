"""s26 (24 Nov 2026): follow-up of the 11 unique nasutus-introgression x selection overlap windows
(primary set I2 x S2 = top 5% fdM x support >= 0.9 any type, SNP-poor removed; results/s25_overlap_windows.tsv).
(1) Core SNP per window: among biallelic SNPs in the 50-kb window with nasutus frequency >= 0.8 and Coast guttatus <= 0.1
    (nasutus-diagnostic; laciniatus excluded), the one with the highest nasutus-like frequency in the South group(s) where the
    window is a selection window (ties: higher nasutus frequency, then lower position). If none, the most differentiated
    (nasutus - Coast) SNP is used and flagged.
(2) nasutus-like allele frequency per South population (939-sample metadata PopID/coordinates) and per focal group.
(3) Genes overlapping the window (IM62 v3.1 annotation with Arabidopsis best hits; orthology not confirmed).
Outputs: results/s26_overlap_cores.tsv, s26_overlap_allele_by_population.tsv, s26_overlap_genes.tsv."""
import csv, subprocess, numpy as np, pandas as pd
from pathlib import Path
D = Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113'); B = Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4')
O = pd.read_csv(D / 'results/s25_overlap_windows.tsv', sep='\t'); O = O[(O.introgression_tier == 'I2') & (O.sweep_tier == 'S2')]
win = O.groupby(['chrom', 'start0']).agg(groups=('group', lambda s: ','.join(sorted(set(s)))), f_dM=('f_dM', 'first'),
                                         types=('type', lambda s: ','.join(f'{g.split("_")[0]}_{g.split("_")[1]}:{t}' for g, t in zip(O.loc[s.index, 'group'], s)))).reset_index()
S = pd.read_csv(D / 'design/samples.tsv', sep='\t')
pm = dict(l.split()[:2] for l in open(B / 'selection_scans/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv') if l.strip())
south = S.loc[S.taxon == 'gutS', 'sample'].tolist(); nas = S.loc[S.taxon == 'nasutus', 'sample'].tolist(); coast = S.loc[S.taxon == 'gutC', 'sample'].tolist()
der = [s for s in south if pm.get(s) == 'south_der_node1194']; anc = [s for s in south if pm.get(s) == 'south_anc_node1145_noSCH']
meta = pd.DataFrame(list(csv.DictReader(open(B / 'metadata/939_with_population_names_with_adaptive_5_zone.reclassified.corrected_guttatus662.csv', encoding='utf-8-sig'))))[['BAM', 'PopID', 'Lat', 'Long']]
code = {'0/0': 0, '0|0': 0, '0/1': 1, '0|1': 1, '1|0': 1, '1/1': 2, '1|1': 2}
def fr(g): g = g[g >= 0]; return g.mean() / 2 if len(g) else np.nan
cores, freqs = [], []
for w in win.itertuples():
    vcf = D / f'dsuite/vcf/{w.chrom}.vcf.gz'
    allv = subprocess.check_output(['bcftools', 'query', '-l', str(vcf)], text=True).split()
    want = set(south + nas + coast); use = [s for s in allv if s in want]; ix = {s: i for i, s in enumerate(use)}
    lines = subprocess.check_output(f"bcftools view -r {w.chrom}:{w.start0 + 1}-{w.start0 + 50000} -s {','.join(use)} -m2 -M2 -v snps {vcf} -Ou | bcftools query -f '%POS[\\t%GT]\\n'",
                                    shell=True, text=True).splitlines()
    rows = []
    for l in lines:
        f = l.split('\t'); g = np.array([code.get(x, -1) for x in f[1:]])
        fn, fc = fr(g[[ix[s] for s in nas if s in ix]]), fr(g[[ix[s] for s in coast if s in ix]])
        flip = fn < .5; gg = np.where(g >= 0, 2 - g, -1) if flip else g
        fn2, fc2 = (1 - fn, 1 - fc) if flip else (fn, fc)
        rows.append(dict(pos1=int(f[0]), f_nas=fn2, f_coast=fc2, f_der=fr(gg[[ix[s] for s in der]]), f_anc=fr(gg[[ix[s] for s in anc]]), g=gg))
    R = pd.DataFrame(rows); diag = R[(R.f_nas >= .8) & (R.f_coast <= .1)]
    target = 'f_der' if 'south_der' in w.groups else 'f_anc'
    if 'south_der' in w.groups and 'south_anc' in w.groups: R['f_both'] = R[['f_der', 'f_anc']].mean(1); diag = diag.assign(f_both=R.loc[diag.index, 'f_both']); target = 'f_both'
    flag = len(diag) > 0
    c = (diag if flag else R.assign(d=R.f_nas - R.f_coast).sort_values('d', ascending=False).head(1)).sort_values([target, 'f_nas', 'pos1'], ascending=[False, False, True]).iloc[0]
    cores.append(dict(chrom=w.chrom, start0=w.start0, groups=w.groups, types=w.types, f_dM=w.f_dM, core_pos1=int(c.pos1), diagnostic_core=flag,
                      n_diagnostic_snps=len(diag), f_nasutus=c.f_nas, f_coast=c.f_coast, f_South_der=c.f_der, f_South_anc=c.f_anc))
    for s, k in ix.items():
        if s in south and c.g[k] >= 0: freqs.append(dict(window=f'{w.chrom}:{w.start0 / 1e6:.2f}', sample=s, copies=int(c.g[k]), focal=pm.get(s, '')))
C = pd.DataFrame(cores); C.to_csv(D / 'results/s26_overlap_cores.tsv', sep='\t', index=False)
G = pd.DataFrame(freqs).merge(meta.rename(columns={'BAM': 'sample'}), on='sample', how='left')
G['Lat'] = pd.to_numeric(G.Lat, errors='coerce'); G['Long'] = pd.to_numeric(G.Long, errors='coerce')
P = G.dropna(subset=['Lat']).groupby(['window', 'PopID']).agg(lat=('Lat', 'mean'), lon=('Long', 'mean'), n_ind=('sample', 'size'),
    freq=('copies', lambda x: x.sum() / (2 * len(x))), n_South_der=('focal', lambda x: int((x == 'south_der_node1194').sum())),
    n_South_anc=('focal', lambda x: int((x == 'south_anc_node1145_noSCH').sum()))).reset_index()
P.to_csv(D / 'results/s26_overlap_allele_by_population.tsv', sep='\t', index=False)
A = pd.read_csv(B / 'selection_scans/sweep_gene_functional_annotation_20261111/results/genome_gene_annotations.tsv', sep='\t')
genes = []
for w in win.itertuples():
    x = A[(A.chrom == w.chrom) & (A.gene_end0 > w.start0) & (A.gene_start0 < w.start0 + 50000)]
    for _, r in x.iterrows():
        genes.append(dict(window=f'{w.chrom}:{w.start0 / 1e6:.2f}', groups=w.groups, gene_id=r.gene_id, start0=r.gene_start0, end0=r.gene_end0,
                          Arabidopsis_id=r.Arabidopsis_id, Arabidopsis_function=r.Arabidopsis_function))
pd.DataFrame(genes).to_csv(D / 'results/s26_overlap_genes.tsv', sep='\t', index=False)
pd.set_option('display.width', 220); print(C.round(3).to_string(index=False)); print(len(genes), 'genes')
