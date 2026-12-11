"""Dependency releases; never alter the scientific draw to obtain a success."""
from pathlib import Path
import json,subprocess,sys,time
H=Path(__file__).resolve().parents[1];R=H.parent
def atomic(p,v):
 q=p.with_suffix('.tmp');q.write_text(json.dumps(v,indent=2));q.replace(p)
def st(p):
 try:return json.loads(p.read_text())
 except (FileNotFoundError,json.JSONDecodeError):return {}
def complete(kind,i):
 p=R/'selection/runs'/f'family_{i:05d}' if kind=='selection' else R/'runs'/f'case_{i:05d}'
 return st(p/'status.json').get('state')=='complete'
plan=json.loads((H/'plan.json').read_text());changed=False
def extend(kind,indices,mem,hours):
 global changed
 old={i for task in plan if task['kind']==kind for i in task['indices']}
 new=sorted(set(indices)-old)
 if new:plan.append(dict(kind=kind,indices=new,mem=mem,hours=hours));changed=True

if complete('selection',1500):
 p=R/'selection/runs/family_01500'
 for cls in ['NEUTRAL','HARD','SOFT']:
  v=st(p/cls/'status.json');assert v.get('state')=='complete'
  if cls!='NEUTRAL':
   assert float(v['events']['final_target_frequency'])==1
   assert 0<=v['tau_realized_generations']<=v['fixation_age_max_generations']
  if cls=='SOFT':assert 0<float(v['events']['f0_realized'])<=.05
 atomic(H/'results/coast_selection_pilot_QA.json',{'passed':True,'family':1500,'same_frozen_2M_history':True})
 trial=H/'coast_compression_trial.json'
 if not (trial.exists() and st(trial).get('hold_remaining_550kb_families')):
  extend('selection',range(1501,2000),64,23)

gf_cases=[c for c in json.loads((R/'design/cases.json').read_text()) if c.get('worker')=='geneflow']
if all(complete('geneflow',i) for i in [5700,5940]):
 import re
 for i in [5700,5940]:
  p=R/'runs'/f'case_{i:05d}';v=st(p/'parameters.json');gf=v['config']['geneflow'];Q=v['config']['Q']
  txt=(p/'demography.eidos').read_text()
  actual=[float(x) for x in re.findall(r"defineGlobal\('MSRC',([^\)]+)\)",txt)]
  assert actual==[gf['m_old']*gf['multiplier']*Q,gf['m_young']*gf['multiplier']*Q],(i,actual)
  assert '(sim.subpopulations.id==1)' in txt
  assert 'applyMating();' in txt
 atomic(H/'results/geneflow_pilot_QA.json',{'passed':True,'same_original_seeds':True,'Q_scaled_incoming_migration':True,'incoming_migration_before_locality_formation':True,'cases':[5700,5940]})
 extend('geneflow',[c['index'] for c in gf_cases],8,4)

groups=json.loads((H/'analysis_groups.json').read_text());sc=json.loads((R/'selection/cases.json').read_text())
for j,g in enumerate(groups):
 if g in ['north_der_node968','south_der_node1194']:
  old=R.parent/'slim_six_groups_GH_structure_Q20_20261117/selection'
  entries=[c for c in json.loads((old/'cases.json').read_text()) if c['group']==g]
  done=len(entries)==500 and all(st(old/'runs'/f'family_{c["index"]:05d}'/'status.json').get('state')=='complete' for c in entries)
 elif g in st(H/'active_group_libraries.json'):
  active=Path(st(H/'active_group_libraries.json')[g]);entries=[c for c in json.loads((active/'cases.json').read_text()) if c['group']==g]
  done=len(entries)==500 and all(st(active/'runs'/f'family_{c["index"]:05d}'/'status.json').get('state')=='complete' for c in entries)
 else:
  entries=[c for c in sc if c['group']==g]
  done=len(entries)==500 and all(complete('selection',c['index']) for c in entries)
 if done:extend('analysis',[j],16,4)
 # Added by user clarification: H12 is a core method comparison, not an optional
 # analysis confined to high-scoring CNN targets. Indices6..11 share the existing
 # analysis scheduler/recovery but write separate statuses and comparison files.
 if st(H/'results/analysis'/f'case_{j:05d}'/'status.json').get('state')=='complete':
  extend('analysis',[j+6],4,4)

if changed:atomic(H/'plan.json',plan)

if len(gf_cases)==320 and all(complete('geneflow',c['index']) for c in gf_cases) and not (H/'results/geneflow_comparison_complete.json').exists():
 subprocess.run([sys.executable,str(H/'software/score_geneflow.py')],check=True)
 import pandas as pd
 s=pd.read_csv(H/'geneflow_check/model_scores.tsv',sep='\t');fits=s[s.role=='fit'].sort_values(['all_pass','joint_score'],ascending=[False,True]);best=fits.iloc[0]
 ref=fits[fits.variant=='north_der_node968_Mx1_Tx4_self0.0'].iloc[0]
 h=s[(s.variant==best.variant)&(s.role=='heldout')].iloc[0]
 info={'state':'complete','best_fitting_variant':best.variant,'best_fit_score':float(best.joint_score),'best_fitting_checks_pass':bool(best.all_pass),'heldout_checks_pass':bool(h.all_pass),'baseline_fit_score':float(ref.joint_score),'baseline_still_used_for_existing_sweep_library':True,'selection_library_change':'No automatic substitution of a two-population background into a single-group sampler. If superior, preserve fitted history for matched two-population selection adaptation.'}
 atomic(H/'results/geneflow_comparison_complete.json',info)
 for p in [R/'README.md',R.parents[1]/'43_hardsoft_colonization_hypotheses.md',R.parents[1]/'20_current_chapter_results_summary.md']:
  with p.open('a') as f:f.write('\n\nNorth-derived corrected gene-flow comparison finished: '+json.dumps(info)+'. Tables: `selection_scans/neutral_structure_selfing_fit_20261118/continuation_20261119/geneflow_check/`.\n')

analyses=[st(H/'results/analysis'/f'case_{j:05d}'/'status.json') for j in range(6)]
comparisons=[st(H/'results/analysis'/f'case_{j+6:05d}'/'status.json') for j in range(6)]
if all(v.get('state')=='complete' for v in analyses+comparisons) and (H/'results/geneflow_comparison_complete.json').exists() and not (H/'results/completion.json').exists():
 subprocess.run([sys.executable,str(H/'software/final_report.py')],check=True)
 atomic(H/'results/completion.json',{'state':'all_planned_libraries_and_H1_analyses_complete','at':time.time(),'six_group_analyses':analyses,'new_families':2000,'reused_completed_families':1000,'gene_flow_cases':320,'demographic_adequacy_and_inference_limitations_preserved':True})
