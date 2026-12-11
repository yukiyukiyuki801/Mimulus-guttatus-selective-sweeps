"""Combine all enrichment tests at diPloSHIC sweep windows (all high-confidence sweeps) into one table for the figure."""
import csv
S='/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans';O=f'{S}/sweep_window_stat_enrichment_20261205/results'
rd=lambda p:list(csv.DictReader(open(p),delimiter='\t'))
lab={('pi','low'):'pi (low)',('tajimas_d','low'):"Tajima's D (low)",('fst','high'):'FST (high)',('dxy','low'):'dxy (low)',('dxy','high'):'dxy (high)'}
out=[]
for r in rd(f'{O}/stat_tail_enrichment_diploshic.tsv')+rd(f'{O}/clr_tail_enrichment_diploshic.tsv'):
    if r['sweep_set']!='all':continue
    name=lab.get((r['stat'],r['tail']),'SweepFinder2 CLR (high)')
    out.append(dict(group=r['group'],statistic=name,tail_pct=round(100*float(r['quantile'])),enrichment=r['enrichment'],p=r['p'],
        classifier_input=name in ('pi (low)',"Tajima's D (low)"),source='25-kb windows' if 'CLR' not in name else '50-kb max'))
for r in rd(f'{O}/extra_stat_tail_enrichment_diploshic.tsv'):
    if r['sweep_set']!='all' or r['stat'] not in ('XPEHH_max','XPEHH_min','Fis'):continue
    name={'XPEHH_max':'XP-EHH (der vs anc)','XPEHH_min':'XP-EHH (der vs anc)','Fis':'Fis (high)'}[r['stat']]
    out.append(dict(group=r['group'],statistic=name,tail_pct=round(100*float(r['quantile'])),enrichment=r['enrichment'],p=r['p'],classifier_input=False,source='25-kb windows'))
for r in rd(f'{S}/pbs_moments_joint_trios_20261119/continuation_20261204/results/pbs_top_tail_enrichment_diploshic.tsv'):
    if r['sweep_set']!='all' or r['branch']=='reference':continue
    for t in (5,1):out.append(dict(group=r['group'],statistic='PBS (high)',tail_pct=t,enrichment=r[f'enrich_top{t}'],p=r[f'p_top{t}'],classifier_input=False,source='25-kb windows, own trio branch'))
for r in rd(f'{S}/hardsoft_colonization_hypotheses_20261112/results/H18_GEA_overlap_diploshic_haplosweep.tsv'):
    if r['sweep_set']=='diPloSHIC':out.append(dict(group=r['group'],statistic='GEA WZA (top 1%, any PC)',tail_pct=1,enrichment=r['ratio'],p=r['p_enrichment'],classifier_input=False,source='H18, 10,000 shifts'))
with open(f'{O}/all_enrichment_at_diploshic_sweeps.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(out)
print(len(out))
