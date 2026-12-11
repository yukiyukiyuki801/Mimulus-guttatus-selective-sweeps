#!/usr/bin/env python3
"""Separate one-population moments fits; never flatten a paired migration model."""
import os, sys, json, time, traceback
from pathlib import Path
import numpy as np
import moments

BASE=Path(os.environ.get('CH4_BASE',Path.cwd())).resolve()
ROOT=BASE/'selection_scans/diploshic_improvement_20261026'
MU=1.5e-8
GROUPS=['coast_anc_node997','coast_der_node1057','north_anc_node672','north_der_node968','south_anc_node1145_noSCH','south_der_node1194']

def write(p,x):
 p.parent.mkdir(parents=True,exist_ok=True); t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(x,indent=2)+'\n');t.replace(p)

def spectrum(name,p,ns,dt=.02):
 fs=moments.Spectrum(moments.LinearSystem_1D.steady_state_1D(int(ns[0])))
 if name=='two_epoch':fs.integrate([p[0]],p[1],dt_fac=dt)
 elif name=='three_epoch':
  fs.integrate([p[0]],p[2],dt_fac=dt);fs.integrate([p[1]],p[3],dt_fac=dt)
 return fs

def fixed_history_spectrum(history,ns,dt=.02):
 nref=history['reference_diploid_Ne']; pts=history['backward_epochs']
 fs=moments.Spectrum(moments.LinearSystem_1D.steady_state_1D(int(ns[0])))*(pts[-1]['Ne']/nref)
 for i in range(len(pts)-2,-1,-1):
  duration=(pts[i+1]['age_generations']-pts[i]['age_generations'])/(2*nref)
  if duration>0:fs.integrate([pts[i]['Ne']/nref],duration,dt_fac=dt)
 return fs

def inputs():
 import csv
 from collections import defaultdict
 ev=defaultdict(list)
 for r in csv.DictReader((BASE/'selection_scans/diploshic_production_inputs/tables/discoal_demography_events.tsv').open(),delimiter='\t'):ev[r['group_id']].append(r)
 pri={r['group_id']:r for r in csv.DictReader((BASE/'selection_scans/diploshic_production_inputs/tables/diploshic_simulation_priors.tsv').open(),delimiter='\t')}
 report=[]
 for gi,group in enumerate(GROUPS):
  pair=group.split('_')[0];target='anc' if '_anc_' in group else 'der';src=BASE/f'selection_scans/slim_{pair}_fourfold_demography_20261025/empirical'
  sums={'fit_background':np.zeros(21),'heldout_background':np.zeros(21)};lengths={k:0 for k in sums};blocks=[]
  for ci in range(1,15):
   d=src/f'Chr_{ci:02d}';meta=json.loads((d/'blocks.json').read_text())
   with np.load(d/'data.npz') as z:
    raw=z['block_sfs_raw'];lens=z['callable_bp']
   assert len(raw)==len(meta)
   for a,L,b in zip(raw,lens,meta):
    # Sum UNFOLDED joint raw counts first, then fold the one-population SFS.
    marginal=a.sum(axis=1 if target=='anc' else 0);assert np.isclose(marginal.sum(),L)
    role=b['role'];sums[role]+=marginal;lengths[role]+=int(L);blocks.append(dict(b,source=str(d/'data.npz')))
  out=ROOT/'demography'/group;out.mkdir(parents=True,exist_ok=True)
  for role,a in sums.items():
   fs=moments.Spectrum(a,pop_ids=[group]).fold();fs.to_file(str(out/('fit.fs' if role=='fit_background' else 'heldout.fs')))
  nref=float(pri[group]['present_ne']);pts=[dict(age_generations=0.,Ne=nref)]
  for r in ev[group]:
   age=float(r['target_year']);ne=float(r['nearest_ne'])
   if ne!=pts[-1]['Ne']:pts.append(dict(age_generations=age,Ne=ne))
  history=dict(reference_diploid_Ne=nref,backward_epochs=pts,source='Original own-clade SMC++ physical history; population0 in all new discoal events')
  write(out/'smcpp_history.json',history)
  info=dict(group=group,pair=pair,target=target,n_diploid=int(pri[group]['n_diploid']),projected_haploids=20,mutation_rate=MU,generation_years=1,fit_callable_bp=lengths['fit_background'],heldout_callable_bp=lengths['heldout_background'],blocks=blocks,source_site_class='Explicit callable fourfold sites, no MAF filter, existing paired callability panel; own UNFOLDED marginal then folded',pair_migration_history_reused=False)
  write(out/'input_provenance.json',info);report.append({k:v for k,v in info.items() if k!='blocks'})
 write(ROOT/'design/demography_inputs.json',report)

def run(index):
 tasks=json.loads((ROOT/'design/demography_tasks.json').read_text());r=tasks[index-1];group=r['group'];name=r['model'];out=ROOT/'demography'/group/name/f"start_{r['start']:02d}";out.mkdir(parents=True,exist_ok=True)
 if (out/'result.json').exists():return
 start=time.monotonic();root=ROOT/'demography'/group;meta=json.loads((root/'input_provenance.json').read_text());data=moments.Spectrum.from_file(str(root/'fit.fs'));held=moments.Spectrum.from_file(str(root/'heldout.fs'));ns=data.sample_sizes;seed=2026102600+index*1009;calls=0
 try:
  if name=='SMCpp':
   history=json.loads((root/'smcpp_history.json').read_text());fs=fixed_history_spectrum(history,ns,.0025);fine=fixed_history_spectrum(history,ns,.00125);theta=4*history['reference_diploid_Ne']*MU*meta['fit_callable_bp'];p=[];names=[];warn=0
  else:
   names={'constant':[],'two_epoch':['nu_recent','T_recent'],'three_epoch':['nu_old','nu_recent','T_old','T_recent']}[name]
   lo=np.array([.001 if k.startswith('nu') else .0001 for k in names]);hi=np.array([1000 if k.startswith('nu') else 30 for k in names]);rng=np.random.default_rng(seed)
   p0=np.exp(rng.uniform(np.log(lo),np.log(hi))) if names else []
   if r['start']==1:p0=[.2,.1] if name=='two_epoch' else [1.,.1,1.,.1] if name=='three_epoch' else []
   def f(p,ns):
    nonlocal calls
    calls+=1
    if calls%20==0:write(out/'progress.json',dict(evaluations=calls,seconds=time.monotonic()-start))
    return spectrum(name,p,ns)
   if names:p,_,opt=moments.Inference.optimize_log_lbfgsb(p0,data,f,lower_bound=lo,upper_bound=hi,maxiter=250,full_output=True,verbose=0);warn=int(opt['warnflag'])
   else:p=[];warn=0
   fs=spectrum(name,p,ns);fine=spectrum(name,p,ns,.01);theta=float(moments.Inference.optimal_sfs_scaling(fs,data));nref=theta/(4*MU*meta['fit_callable_bp'])
   if name=='constant':pts=[dict(age_generations=0.,Ne=nref)]
   elif name=='two_epoch':pts=[dict(age_generations=0.,Ne=nref*p[0]),dict(age_generations=2*nref*p[1],Ne=nref)]
   else:pts=[dict(age_generations=0.,Ne=nref*p[1]),dict(age_generations=2*nref*p[3],Ne=nref*p[0]),dict(age_generations=2*nref*(p[2]+p[3]),Ne=nref)]
   # Scale discoal to present Ne; moments uses ancestral/root Ne internally.
   history=dict(reference_diploid_Ne=float(pts[0]['Ne']),moments_root_diploid_Ne=nref,backward_epochs=pts,source='Fresh own-clade one-population moments fit')
  predicted=fs*theta;ratio=meta['heldout_callable_bp']/meta['fit_callable_bp'];ll=float(moments.Inference.ll(predicted,data));fine_ll=float(moments.Inference.ll(fine*theta,data));hll=float(moments.Inference.ll(predicted*ratio,held))
  result=dict(state='complete',group=group,model=name,start=r['start'],parameters=dict(zip(names,map(float,p))),seed=seed,optimizer_converged=warn==0,optimizer_warnflag=warn,fit_poisson_ll=ll,heldout_poisson_ll=hll,dt_halving_ll_change=fine_ll-ll,theta_fit=theta,history=history,seconds=time.monotonic()-start,evaluations=calls,projection=20,selection_parameters_fitted=False,moments_version=moments.__version__)
  assert np.isfinite([ll,hll,theta,fine_ll]).all() and theta>0
  np.savez_compressed(out/'expected_sfs.npz',fit=np.asarray(predicted),heldout=np.asarray(predicted*ratio),mask=np.ma.getmaskarray(predicted));fs.to_file(str(out/'expected_unit_theta.fs'))
 except Exception as e:result=dict(state='failed',group=group,model=name,error=repr(e),traceback=traceback.format_exc(),seconds=time.monotonic()-start)
 write(out/'result.json',result);print(json.dumps(result),flush=True)
 if result['state']=='failed':raise SystemExit(1)

if __name__=='__main__':
 if sys.argv[1]=='inputs':inputs()
 else:run(int(sys.argv[1]))
