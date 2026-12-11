#!/usr/bin/env python3
"""species-level introgression. Step 1: taxon/sample table.
guttatus: the corrected 662 Hutchinson samples, split by iqtree_three_clade (north/south/coast).
non-guttatus: the phylogenetically checked species-tree samples (original species identification / Supp_table_1
lineages; TBD reclassifications never used), minus the 7 anomalous tips; nudatus/pardalis not used.
batch control: guttatus individuals present in BOTH the Hutchinson VCF and the Coughlan-lab VCF (exact ID match);
the same individuals called by the two pipelines form taxa ctlHut / ctlLab."""
import re, subprocess, pandas as pd
B = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4'; R = f'{B}/selection_scans/species_level_introgression_20261113'
NG = f'{B}/selection_scans/nonguttatus_overlap_introgression_20261112'
HUT = f'{B}/smcpp_runs/smcpp_final/vcf/hutchinson_unfiltered.vcf.gz'
LAB = '/home/mf2235/ycga_work/vcfs/allIndv_PlusPorch_rename.allSites.vcf.gz'
q = lambda v: subprocess.run(['bash', '-lc', f'module load BCFtools/1.21-GCC-12.2.0; bcftools query -l {v}'], capture_output=True, text=True).stdout.split()
hut, lab = q(HUT), q(LAB)
meta = pd.read_csv(f'{B}/iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv')
g662 = [l.strip() for l in open(f'{B}/diversity_4fold_callable_no_maf_662_corrected/samples/guttatus_662.samples.txt')]
m = meta.set_index('BAM').loc[g662]
rows = [dict(sample=s, dataset='hutchinson', taxon='gut' + c[0].upper(), clade_detail=c) for s, c in zip(g662, m.iqtree_three_clade.str.lower())]
sp = pd.read_csv(f'{NG}/species_tree/samples.tsv', sep='\t'); tl = pd.read_csv(f'{NG}/species_tree/tip_labels.tsv', sep='\t')
drop = set(pd.read_csv(f'{NG}/results/T2_dropped_samples.tsv', sep='\t').dropped_tip)
sp = sp.merge(tl, on='vcf_sample'); sp = sp[(sp.taxon != 'guttatus') & ~sp.tip_label.isin(drop) & (sp.taxon != 'glabratus_outgroup_Porch')]
for r in sp.itertuples():
    rows.append(dict(sample=r.vcf_sample, dataset='hutchinson' if r.source == 'hutchinson' else 'lab', taxon=r.taxon, clade_detail=r.group))
# 35 untreed lab samples that passed the nearest-neighbour placement check (s1 after p1/p2; results/untreed_lab_sample_placement.tsv)
pl = pd.read_csv(f'{R}/results/untreed_lab_sample_placement.tsv', sep='\t')
for r in pl[pl.accepted & ~pl.possible_duplicate_of_ref].itertuples():
    rows.append(dict(sample=r.sample, dataset='lab', taxon=r.nominal_taxon, clade_detail=r.nominal_taxon + '_placement_checked'))
# paired batch-control individuals: lab guttatus files, exact ID = Hutchinson name before '_abra2'/'_clean'
mem = pd.read_csv(f'{NG}/design/coughlan_lab_per_species_vcf_membership.tsv', sep='\t', header=None, names=['file', 'bam'])
mem['id'] = mem.bam.str.replace(r'.*/', '', regex=True).str.replace(r'\..*', '', regex=True)
labgut = mem[mem.file.str.contains('guttatus')].drop_duplicates('id')
hid = {re.split(r'_abra2|_clean', s)[0]: s for s in g662}
pairs = [(hid[i], i) for i in labgut.id if i in hid and i in lab]
for h, l in pairs:
    rows.append(dict(sample=h, dataset='hutchinson', taxon='ctlHut', clade_detail=m.loc[h, 'iqtree_three_clade']))
    rows.append(dict(sample=l, dataset='lab', taxon='ctlLab', clade_detail=m.loc[h, 'iqtree_three_clade']))
rows.append(dict(sample='Porch', dataset='lab', taxon='Porch', clade_detail='glabratus_outgroup'))  # outgroup (M. glabratus per Supp_table_1)
T = pd.DataFrame(rows)
assert T[T.dataset == 'hutchinson']['sample'].isin(hut).all() and T[T.dataset == 'lab']['sample'].isin(lab).all()
T.to_csv(f'{R}/design/samples.tsv', sep='\t', index=False)
for d in ('hutchinson', 'lab'):
    x = T[T.dataset == d]; x[['sample']].drop_duplicates().to_csv(f'{R}/design/{d}.samples.txt', index=False, header=False)
print(T.groupby(['taxon', 'dataset']).size()); print(T[T.taxon == 'ctlHut'].clade_detail.value_counts())
