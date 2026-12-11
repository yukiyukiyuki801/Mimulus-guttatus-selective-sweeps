from pathlib import Path
import json,csv,time,statistics
R=Path(__file__).resolve().parent.parent
H=R.parent/'neutral_structure_selfing_fit_20261118/continuation_20261119'
def read(p):
 try:return json.loads(p.read_text())
 except (FileNotFoundError,json.JSONDecodeError):return {}
def atomic(p,v):
 q=p.with_suffix('.tmp');q.write_text(json.dumps(v,indent=2));q.replace(p)
if (R/'design/USER_STOPPED.json').exists():raise SystemExit(0)
rows=[];estimated={100:[],200:[]};complete=[]
for i in range(3):
 p=R/'selection/runs'/f'family_{i:05d}';st=read(p/'status.json');complete.append(st.get('state')=='complete')
 setup=read(p/'setup_timing.json').get('seconds')
 neutral_obs=read(p/'NEUTRAL/observation_timing.json').get('seconds')
 for age in [100,200]:
  native=[];obs=[];n=0
  for typ in ['HARD','SOFT']:
   q=p/f'{typ}_{age}';forward=read(q/'forward_complete.json');v=read(q/'status.json');par=read(q/'parameters.json');attempts=[]
   if (q/'attempts.tsv').exists():
    with (q/'attempts.tsv').open() as f:attempts=list(csv.DictReader(f,delimiter='\t'))
   sec=forward.get('native_seconds');ob=read(q/'observation_timing.json').get('seconds')
   if sec is not None:native.append(sec)
   if ob is not None:obs.append(ob)
   if v.get('state')=='complete':
    assert v['fixation_age_max_generations']==age and 0<=v['tau_realized_generations']<=age
    assert float(v['events']['final_target_frequency'])==1
    if typ=='SOFT':assert 0<float(v['events']['f0_realized'])<=.05
    n+=1
   rows.append({'family':i,'fixation_age_max':age,'type':typ,'state':v.get('state','not_complete'),'native_seconds':sec,'observation_seconds':ob,'attempts':len(attempts),'last_outcome':attempts[-1]['outcome'] if attempts else None,'s':par.get('s_genic_unscaled'),'f0_requested':par.get('f0_requested'),'realized_fixation_age':v.get('tau_realized_generations')})
  if n==2 and len(native)==2 and len(obs)==2 and setup is not None and neutral_obs is not None:
   estimated[age].append(setup+max(native)+sum(obs)+neutral_obs)
if rows:
 with (R/'results/timing_comparison.tsv').open('w') as f:
  writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');writer.writeheader();writer.writerows(rows)
summary={str(age):{'completed_pairs':len(v),'estimated_standalone_seconds':v,'median_seconds':statistics.median(v) if v else None,'maximum_seconds':max(v) if v else None} for age,v in estimated.items()}
explicit=read(R/'design/selected_window.json').get('authority')=='explicit_user_selection'
info={'state':'selected100_production' if explicit else 'trial_complete' if all(complete) else 'trial_running','at':time.time(),'families_complete':sum(complete),'families_total':3,'window_summary':summary,'estimate_definition':'measured shared setup + slower hard/soft branch wall time + neutral/hard/soft observation; not a separately measured single-window job','full_production_requires':'User explicitly selected100; prior automatic runtime gate is advisory and does not block production' if explicit else 'all3paired trials complete; original parameter draws retained; practical median<=3h and maximum<=6h; prefer100','200_generation_comparison':'retired by user; completed outputs preserved' if explicit else 'active'}
atomic(R/'results/status.json',info)
if all(complete) and not (R/'results/decision.json').exists():
 practical={age:len(v)==3 and statistics.median(v)<=3*3600 and max(v)<=6*3600 for age,v in estimated.items()}
 selected=100 if practical[100] else 200 if practical[200] else None
 decision={'selected_max_age':selected,'prefer100_if_practical':True,'practical':practical,'window_summary':summary,'all_draws_retained':True,'decision':'release497remaining families' if selected else 'hold production: neither window meets practical runtime criterion'}
 atomic(R/'results/decision.json',decision)
 if selected:
  atomic(R/'design/selected_window.json',decision)
 for p in [R/'README.md',R.parents[1]/'43_hardsoft_colonization_hypotheses.md',R.parents[1]/'20_current_chapter_results_summary.md']:
  with p.open('a') as f:f.write('\n\nCoast-derived100/200fixation timing comparison: '+json.dumps(decision)+'. Full timing table: `selection_scans/coast_der_fixage100_200_550kb_20261119/results/timing_comparison.tsv`.\n')
selected=read(R/'design/selected_window.json').get('selected_max_age')
if selected:
 plan=json.loads((H/'plan.json').read_text());existing={i for task in plan if task['kind']=='age_compare' for i in task['indices']};new=sorted(set(range(500))-existing)
 if new:plan.append({'kind':'age_compare','indices':new,'mem':64,'hours':23});atomic(H/'plan.json',plan)
 libs=read(H/'active_group_libraries.json');libs['coast_der_node1057']=str(R/'selection');atomic(H/'active_group_libraries.json',libs)
 frozen=R/'selection/coast_der_node1057.frozen.json';f=read(frozen)
 if f.get('trial_not_production',False):
  f.update(trial_not_production=False,selected_production_fixation_window=[0,selected],production_authorization=read(R/'design/selected_window.json').get('authorization','user prefers100ifpractical; paired trial runtime criterion passed'))
  atomic(frozen,f)
 for c in json.loads((R/'selection/cases.json').read_text()):
  p=R/'selection/runs'/f'family_{c["index"]:05d}'
  if read(p/'status.json').get('state')!='complete':continue
  for typ in ['HARD','SOFT']:
   link=p/typ
   if not link.exists():link.symlink_to(f'{typ}_{selected}')
