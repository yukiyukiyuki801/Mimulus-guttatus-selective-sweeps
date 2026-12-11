"""s22 (24 Nov 2026): frequency of the nasutus-like allele at the four South candidate core SNPs (the
nasutus-diagnostic cores of the case-study windows: nasutus freq >= 0.88, Coast <= 0.09; results/south_case_core_ehh_summary.tsv)
in every South guttatus population, from the merged genotypes (dsuite/vcf). Populations = PopID from the 939-sample metadata, with its
coordinates; nasutus sampling sites from the same metadata (Hutchinson nasutus) and the non-guttatus coordinate table.
The nasutus-like allele is the allele whose frequency in nasutus exceeds 0.5. Output: results/s22_nasutus_allele_by_population.tsv."""
import subprocess, csv, numpy as np, pandas as pd
from pathlib import Path
D = Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113'); B = Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4')
S = pd.read_csv(D / 'design/samples.tsv', sep='\t')
meta = pd.DataFrame(list(csv.DictReader(open(B / 'metadata/939_with_population_names_with_adaptive_5_zone.reclassified.corrected_guttatus662.csv', encoding='utf-8-sig'))))
meta = meta[['BAM', 'PopID', 'Lat', 'Long']].rename(columns={'BAM': 'sample'})
pm = dict(l.split()[:2] for l in open(B / 'selection_scans/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv') if l.strip())
cores = pd.read_csv(D / 'results/south_case_core_ehh_summary.tsv', sep='\t')[['chrom', 'start0', 'core_pos1']].drop_duplicates()
south = S.loc[S.taxon == 'gutS', 'sample'].tolist(); nas = S.loc[S.taxon == 'nasutus', 'sample'].tolist()
code = {'0/0': 0, '0|0': 0, '0/1': 1, '0|1': 1, '1|0': 1, '1/1': 2, '1|1': 2}
rows = []
for _, c in cores.iterrows():
    vcf = D / f'dsuite/vcf/{c.chrom}.vcf.gz'
    allv = subprocess.check_output(['bcftools', 'query', '-l', str(vcf)], text=True).split()
    want = set(south + nas); use = [s for s in allv if s in want]  # VCF order = bcftools output order
    out = subprocess.check_output(['bcftools', 'query', '-r', f'{c.chrom}:{c.core_pos1}', '-s', ','.join(use), '-f', '%POS[\t%GT]\n', str(vcf)], text=True).splitlines()
    line = [l for l in out if l.split('\t')[0] == str(c.core_pos1)][0].split('\t')[1:]
    g = pd.Series([code.get(x, -1) for x in line], index=use)
    gn = g[[s for s in use if s in nas]]; gn = gn[gn >= 0]; nas_alt = gn.mean() / 2
    flip = nas_alt < .5
    for s in use:
        if g[s] < 0: continue
        d = 2 - g[s] if flip else g[s]
        rows.append(dict(window=f'{c.chrom}:{c.start0 / 1e6:.2f} Mb (core {c.core_pos1})', sample=s, taxon='nasutus' if s in nas else 'South guttatus',
                         focal_group=pm.get(s, ''), nasutus_like_copies=int(d)))
G = pd.DataFrame(rows).merge(meta, on='sample', how='left')
G['Lat'] = pd.to_numeric(G.Lat, errors='coerce'); G['Long'] = pd.to_numeric(G.Long, errors='coerce')
P = G[G.taxon == 'South guttatus'].dropna(subset=['Lat']).groupby(['window', 'PopID']).agg(
    lat=('Lat', 'mean'), lon=('Long', 'mean'), n_ind=('sample', 'size'), freq=('nasutus_like_copies', lambda x: x.sum() / (2 * len(x))),
    n_South_der=('focal_group', lambda x: int((x == 'south_der_node1194').sum())), n_South_anc=('focal_group', lambda x: int((x == 'south_anc_node1145_noSCH').sum()))).reset_index()
P.to_csv(D / 'results/s22_nasutus_allele_by_population.tsv', sep='\t', index=False)
N = G[G.taxon == 'nasutus'].dropna(subset=['Lat'])[['PopID', 'Lat', 'Long']].drop_duplicates()
ng = pd.read_csv(B / 'metadata/non_guttatus_110_coordinates_20261114.tsv', sep='\t'); ng = ng[ng.species.str.contains('nasutus', na=False)]
N = pd.concat([N.rename(columns={'Lat': 'lat', 'Long': 'lon'})[['lat', 'lon']], ng.rename(columns={'latitude': 'lat', 'longitude': 'lon'})[['lat', 'lon']]]).drop_duplicates()
N.to_csv(D / 'results/s22_nasutus_sites.tsv', sep='\t', index=False)
print(P.groupby('window').apply(lambda x: pd.Series(dict(pops=len(x), mean_freq=x.freq.mean(), max_freq=x.freq.max()))).round(3)); print(len(N), 'nasutus sites')
