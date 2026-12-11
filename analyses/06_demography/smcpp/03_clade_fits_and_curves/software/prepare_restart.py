"""Preserve and select real native outputs for same-case technical recovery."""
from pathlib import Path
import json,re,shutil,time,hashlib

def read_valid(p):
 try:return json.loads(p.read_text())
 except (OSError,json.JSONDecodeError):return None

def full_phase(z,window):
 return bool(z and z.get('alpha')==window and 'model' in z and all(len(x)>2 for x in z.get('hidden_states',{}).values()) and z.get('hidden_states'))

def prepare(out,argv,window,budget,job,dataset):
 out=Path(out);old=read_valid(out/'command.json')
 if old:assert old['argv']==list(map(str,argv)),'Native input/seed/argument identity differs;do not reuse outputs'
 final=read_valid(out/'model.final.json')
 if full_phase(final,window):
  assert final['model']['pid']==dataset and set(final['hidden_states'])=={dataset},'Completed output population identity differs'
  return dict(training_complete=True,environment={},reason='Author final JSON is from full-window phase;initial alpha1 final cannot count')
 points={}
 for p in out.glob('.model.iter*.json'):
  z=read_valid(p)
  if full_phase(z,window):
   assert z['model']['pid']==dataset and set(z['hidden_states'])=={dataset},'Checkpoint population identity differs'
   points[int(re.search(r'iter(\d+)',p.name)[1])]=p
 chosen=next((i for i in sorted(points,reverse=True) if i<budget and (i==0 or i-1 in points)),None)
 if chosen is None:return dict(training_complete=False,environment={},reason='No complete full-phase E-step checkpoint;fresh native initialization')
 log=(out/'.debug.txt').read_text(errors='replace');order=None
 for section in reversed(re.split(r'EM iteration \d+ of \d+\.\.\.',log)):
  if 'scale Q(' in section and 'Updating rho' in section:
   order=sorted(['ScaleOptimizer','ParameterOptimizer'],key=lambda name:section.index('scale Q(' if name=='ScaleOptimizer' else 'Updating rho'));break
 assert order,'Cannot recover actual native scale/rho observer order from original lineage'
 archive=out/'resource_checkpoint_archive'/f'{int(time.time_ns())}_{job}';archive.mkdir(parents=True)
 for p in list(out.glob('.model.iter*.json'))+[out/'model.final.json',out/'.debug.txt',out/'command.json']:
  if p.exists():shutil.copy2(p,archive/p.name)
 env=dict(SMCPP_RESUME_POINT=str(archive/points[chosen].name),SMCPP_RESUME_INDEX=str(chosen),SMCPP_RESUME_MATH_ORDER=json.dumps(order))
 if chosen:env['SMCPP_RESUME_PREVIOUS']=str(archive/points[chosen-1].name)
 return dict(training_complete=False,environment=env,checkpoint_index=chosen,completed_M_steps=chosen,remaining_M_steps=budget-chosen,total_M_step_budget=budget,math_observer_order=order,original_native_outputs_preserved=str(archive))
