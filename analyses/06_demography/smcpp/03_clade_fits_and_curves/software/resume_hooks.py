"""Resume the author's optimizer at an author-written post-E-step checkpoint.

The native initialization is replayed to reconstruct its fixed regularization
penalty and data filters. The saved model/rho/alpha and remaining M-step budget
are restored. The HMM, objective, coordinate order and optimizer are untouched.
"""
import json,os
from pathlib import Path

def install():
 from smcpp.analysis.analysis import Analysis
 from smcpp import model
 from smcpp.optimize.plugins.analysis_saver import AnalysisSaver
 import numpy as np
 old_run=Analysis.run;old_save=AnalysisSaver.update
 def save(self,message,*args,**kw):
  a=kw['analysis'];new=dict(kw)
  # Global iteration numbers are restored in the optimizer callback below.
  old_save(self,message,*args,**new)
  stop=os.environ.get('SMCPP_TEST_STOP_AT_ESTEP')
  if stop is not None and message=='post E-step' and a.alpha==10 and new['i']==int(stop):raise SystemExit(77)
 def run(a,niter=None):
  src=os.environ.get('SMCPP_RESUME_POINT')
  if niter is not None or not src:return old_run(a,niter)
  saved=json.loads(Path(src).read_text());i=int(os.environ['SMCPP_RESUME_INDEX']);budget=a._niter
  assert 0<=i<budget
  expected={k:list(v) for k,v in a.hidden_states.items()}
  assert expected.keys()==saved['hidden_states'].keys()
  for k in expected:assert np.array_equal(expected[k],saved['hidden_states'][k]),'Hidden-state construction differs'
  assert a.model.N0==saved['model']['N0']
  restored=getattr(model,saved['model']['class']).from_dict(saved['model'])
  assert np.array_equal(a.model.knots,restored.knots),'Knot construction differs'
  assert a.alpha==saved['alpha']
  # The author's observers live in an unordered WeakSet. Preserve the actual
  # ScaleOptimizer/rho order seen in this lineage; otherwise a restart can
  # change the numerical optimization path even with the same seed.
  order=json.loads(os.environ['SMCPP_RESUME_MATH_ORDER'])
  observers=list(a._optimizer.observers)
  positions=[j for j,o in enumerate(observers) if type(o).__name__ in order]
  byname={type(o).__name__:o for o in observers if type(o).__name__ in order}
  assert len(positions)==len(order)==len(byname)
  for j,name in zip(positions,order):observers[j]=byname[name]
  a._optimizer.observers=observers
  # Restore the previous likelihood through native recomputation, rather
  # than using the rounded log text in its convergence test.
  previous=os.environ.get('SMCPP_RESUME_PREVIOUS')
  if i:
   assert previous
   prev=json.loads(Path(previous).read_text())
   a.model=getattr(model,prev['model']['class']).from_dict(prev['model'])
   a.rho=prev['rho'];a.alpha=prev['alpha'];a.E_step();previous_LL=float(a.loglik())
   for o in observers:
    if type(o).__name__=='LoglikelihoodMonitor':o._old_loglik=previous_LL
  a.model=restored;a.rho=saved['rho'];a.alpha=saved['alpha']
  old_update=a._optimizer.update_observers
  def global_callbacks(message,*args,**kw):
   if 'i' in kw:kw['i']+=i
   if 'niter' in kw:kw['niter']=budget
   return old_update(message,*args,**kw)
  a._optimizer.update_observers=global_callbacks
  rec=dict(checkpoint=src,completed_M_steps=i,remaining_M_steps=budget-i,total_M_step_budget=budget,regularization_penalty_reconstructed=float(a._penalty),native_optimizer_and_coordinate_order_unchanged=True)
  Path(a._args.outdir,'resume_applied.json').write_text(json.dumps(rec,indent=2)+'\n')
  return old_run(a,budget-i)
 Analysis.run=run;AnalysisSaver.update=save
