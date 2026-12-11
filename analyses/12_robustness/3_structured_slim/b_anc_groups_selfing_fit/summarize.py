# Separate of summarize.py (18 Nov 2026): grid size 20 settings; adds real-window tail diagnostics.
from pathlib import Path
import json,numpy as np,pandas as pd
from scipy.stats import wasserstein_distance
R=Path(__file__).resolve().parent.parent;cases=json.loads((R/'design/cases.json').read_text());configs=json.loads((R/'design/configs.json').read_text());ecases=json.loads((R/'design/empirical_cases.json').read_text());rows=[];emp=[]
def mfile(p):return p/'corrected_metrics.json' if (p/'corrected_metrics.json').exists() else p/'metrics.json'
def wfile(p,name):return p/'corrected_unphased_windows.tsv.gz' if name=='unphased_windows.tsv.gz' and (p/'corrected_unphased_windows.tsv.gz').exists() else p/name
for c in ecases:
 out=R/'empirical'/c['group']/f'rep_{c["replicate"]:03d}';p=mfile(out)
 if p.exists():emp.append(dict(group=c['group'],replicate=c['replicate'],role=c['role'],**json.loads(p.read_text())))
for c in cases:
 out=R/'runs'/f'case_{c["index"]:05d}';p=out/'status.json'
 if p.exists() and json.loads(p.read_text()).get('state')=='complete':rows.append(dict(**c,**json.loads(mfile(out).read_text())))
E=pd.DataFrame(emp);T=pd.DataFrame(rows);E.drop(columns=['donor']).to_csv(R/'results/empirical_metrics.tsv',sep='\t',index=False);T.to_csv(R/'results/simulation_metrics.tsv',sep='\t',index=False);comparison=[];distribution=[];scores=[]
metrics=['pi','heterozygosity','Fis','within_Fst','rare_fraction','LD_0_5000','LD_5000_20000']
for (g,variant,role),s in T.groupby(['group','variant','role']):
 e=E[(E.group==g)&(E.role==role)];cfg=configs[variant]
 if len(s)<(100 if role=='confirmation' else 14 if role=='fit' else 6) or len(e)<len(s):continue
 demo=[];checks=[]
 for key in metrics:
  obs=e[key].mean();pred=s[key].mean();unit=.1 if key in ['Fis','within_Fst'] else max(abs(obs)*(.35 if key.startswith('LD') else .2),1e-8);err=(pred-obs)/unit;demo.append(err*err);checks.append(bool(np.isfinite(err) and abs(err)<=1));comparison.append(dict(group=g,variant=variant,role=role,metric=key,observed=obs,predicted=pred,ratio=pred/obs if obs else np.nan,n=len(s)))
 trackscore={};trackpass={}
 for track,filename,level,ratio in [('G','unphased_windows.tsv.gz','G12','G2G1'),('H','haplotype_windows.tsv.gz','H12','H2H1')]:
  xr=pd.concat([pd.read_csv(wfile(R/'empirical'/g/f'rep_{int(i):03d}',filename),sep='\t') for i in s.replicate],ignore_index=True)
  xs=pd.concat([pd.read_csv(wfile(R/'runs'/f'case_{int(i):05d}',filename),sep='\t') for i in s['index']],ignore_index=True)
  assert xr[level].between(0,1).all() and xs[level].between(0,1).all(),(g,variant,track,'invalid homozygosity')
  upper=xr[level].quantile(.95);rb=xr[xr[level]<=upper];sb=xs[xs[level]<=upper];cuts=np.unique(np.r_[0,rb[level].quantile([.25,.5,.75]).values,upper]);unit=max(.25*rb[level].median(),.02);w=wasserstein_distance(rb[level],sb[level])/unit if len(sb) else np.inf;errs=[];valid=True
  distribution.append(dict(group=g,variant=variant,role=role,track=track,kind='bulk_Wasserstein_scaled',observed=0,predicted=w,real_n=len(rb),sim_n=len(sb),upper_fit_cutoff=upper))
  for j,(lo,hi) in enumerate(zip(cuts[:-1],cuts[1:])):
   a=rb[(rb[level]>=lo)&((rb[level]<=hi) if j==len(cuts)-2 else (rb[level]<hi))];b=sb[(sb[level]>=lo)&((sb[level]<=hi) if j==len(cuts)-2 else (sb[level]<hi))];err=(b[ratio].mean()-a[ratio].mean())/.15
   if len(a):valid &= len(a)>=20 and len(b)>=20 and np.isfinite(err);errs.append(err*err)
   distribution.append(dict(group=g,variant=variant,role=role,track=track,kind='conditional_'+ratio,bin_low=lo,bin_high=hi,observed=a[ratio].mean(),predicted=b[ratio].mean(),real_n=len(a),sim_n=len(b),upper_fit_cutoff=upper))
  value=(w*w+np.mean(errs))/2 if valid else np.inf;trackscore[track]=value;trackpass[track]=bool(valid and w<=1 and all(x<=1 for x in errs) and np.isfinite(s['G12' if track=='G' else 'H12_mean']).all())
  tailq={q:float((xr[level]>xs[level].quantile(q)).mean()) for q in [.95,.99]};trackscore[track+'_tail95']=tailq[.95];trackscore[track+'_tail99']=tailq[.99]  # diagnostic: real windows above sim quantile
  comparison.append(dict(group=g,variant=variant,role=role,metric=level+'_bulk_median',observed=rb[level].median(),predicted=sb[level].median(),ratio=sb[level].median()/rb[level].median(),n=len(s)))
 scores.append(dict(group=g,variant=variant,role=role,n=len(s),demographic_score=np.mean(demo),G_score=trackscore['G'],H_score=trackscore['H'],joint_score=np.mean([np.mean(demo),trackscore['G'],trackscore['H']]),G_tail95=trackscore['G_tail95'],G_tail99=trackscore['G_tail99'],H_tail95=trackscore['H_tail95'],H_tail99=trackscore['H_tail99'],demographic_pass=all(checks),G_pass=trackpass['G'],H_pass=trackpass['H'],all_pass=all(checks) and all(trackpass.values())))
pd.DataFrame(comparison).to_csv(R/'results/fit_comparison_G_and_H.tsv',sep='\t',index=False);pd.DataFrame(distribution).to_csv(R/'results/conditional_G_and_H_fit.tsv',sep='\t',index=False);S=pd.DataFrame(scores);S.to_csv(R/'results/model_scores.tsv',sep='\t',index=False);best=[]
if len(S):
 for g,x in S[S.role=='fit'].groupby('group'):
  initial=T[(T.group==g)&T.role.isin(['fit','heldout'])]
  if len(initial)!=sum(1 for c in cases if c['group']==g):continue  # all grid cases for this group complete (round 1 + refinement)
  # Selection uses fitting families only; heldout performance cannot change the selected candidate.
  x=x.sort_values(['all_pass','joint_score'],ascending=[False,True]);a=x.iloc[0];v=a['variant'];h=S[(S.group==g)&(S.variant==v)&(S.role=='heldout')];f=S[(S.group==g)&(S.variant==v)&(S.role=='confirmation')]
  best.append(dict(group=g,variant=v,fit_score=a.joint_score,fit_pass=bool(a.all_pass),heldout_score=float(h.iloc[0].joint_score) if len(h) else None,heldout_pass=bool(h.iloc[0].all_pass) if len(h) else False,preliminary_acceptable=bool(a.all_pass and len(h) and h.iloc[0].all_pass),confirmation_n=int(f.iloc[0]['n']) if len(f) else 0,confirmation_pass=bool(f.iloc[0].all_pass) if len(f) else False))
pd.DataFrame(best).to_csv(R/'results/best_models.tsv',sep='\t',index=False)
(R/'results/grid_report.json').write_text(json.dumps(dict(completed_simulations=len(T),total_simulations=len(cases),empirical_contexts=len(E),groups=6,Q_by_group={c['group']:c['Q'] for c in json.loads((R/'design/configs.json').read_text()).values()},models_ranked=len(best),selection_uses_fit_only=True,acceptance_tolerances_are_project_adaptations=True),indent=2))
