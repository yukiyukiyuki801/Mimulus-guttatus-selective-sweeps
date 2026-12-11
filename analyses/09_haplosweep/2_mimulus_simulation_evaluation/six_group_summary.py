"""six-group HaploSweep evaluation summary (paper scope: significant true hard/soft SNPs, P(iHSL)<0.01).
AUC: selection vs neutral = vote_selection; hard vs soft = vote_hard_conditional. Output results_summary/six_group_paper_scope_summary.tsv"""
import pandas as pd,glob
P=pd.concat(pd.read_csv(f,sep='\t') for f in glob.glob('runs/analyze_001*/performance.tsv'))
A=pd.concat(pd.read_csv(f,sep='\t') for f in glob.glob('runs/analyze_001*/AUC.tsv'))
p=P[P.scope=='iHSL_p01_paper_HS_truth']
w=p.pivot_table(index=['cohort','haplotypes'],columns='truth',values=['recall','precision']).round(2)
a=A[((A.contrast=='selection_vs_neutral')&(A.score=='vote_selection'))|((A.contrast=='hard_vs_soft')&(A.score=='vote_hard_conditional'))].pivot_table(index='cohort',columns='contrast',values='AUC').round(2)
o=w.reset_index(); o.columns=['_'.join(c).strip('_') for c in o.columns]; o=o.merge(a.reset_index(),on='cohort')
o.to_csv('results_summary/six_group_paper_scope_summary.tsv',sep='\t',index=False); print(o.to_string())
