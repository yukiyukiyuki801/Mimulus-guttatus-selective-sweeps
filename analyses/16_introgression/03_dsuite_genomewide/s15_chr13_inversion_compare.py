"""long table of native Dsuite f-branch values (p<0.01; Bonferroni flag 0.05/220)
for all informative sites and a fourfold-only sensitivity: whole genome (original), whole genome without the Chr_13 inversion, Chr_13 outside the inversion, and inside the inversion."""
import pandas as pd
R='/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113'
O=f'{R}/dsuite/out/chr13_inversion_20261118'
src={'genome_all':f'{R}/dsuite/out/main/fbranch_{{p}}.txt','genome_no_inv13':f'{O}/fbranch_genome_noinv13_{{p}}.txt',
     'chr13_outside_inv':f'{O}/fbranch_chr13out_{{p}}.txt','chr13_inversion':f'{O}/fbranch_inv13_{{p}}.txt'}
F4=f'{R}/dsuite/out/fourfold_chr13_inversion_20261118'
src.update({'4f_'+k:f'{F4}/fbranch_{k2}_{{p}}.txt' for k,k2 in [('genome_all','genome_all'),('genome_no_inv13','genome_noinv13'),('chr13_outside_inv','chr13out'),('chr13_inversion','inv13')]})
def rd(f): x=pd.read_csv(f,sep='\t',nrows=22); return x.drop(columns='Outgroup').melt(id_vars=['branch','branch_descendants'],var_name='P3',value_name='fb')
out=None
for k,f in src.items():
    a=rd(f.format(p='p0.01')).rename(columns={'fb':k}); b=rd(f.format(p='p0.000227')).rename(columns={'fb':k+'_bonf'})
    a[k+'_bonf_sig']=b[k+'_bonf']>0; out=a if out is None else out.merge(a,on=['branch','branch_descendants','P3'])
out=out.dropna(subset=['genome_all'])
keep=out[[c for c in src]].max(axis=1)>=0.02
out[keep].sort_values('genome_all',ascending=False).to_csv(f'{R}/results/fbranch_chr13_inversion_comparison.tsv',sep='\t',index=False)
pd.set_option('display.width',250); print(out[keep].sort_values('genome_all',ascending=False)[['branch_descendants','P3']+list(src)].round(3).to_string(index=False))
