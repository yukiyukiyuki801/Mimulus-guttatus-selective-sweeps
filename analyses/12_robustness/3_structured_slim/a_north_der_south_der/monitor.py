from pathlib import Path
import json,subprocess,time,collections
from stages import advance
R=Path(__file__).resolve().parent.parent;B=R.parent.parent;PY=B/'tools/slim_origin_env/bin/python';start=time.time();reported={}
def atomic(p,v):
 t=p.with_suffix('.tmp');t.write_text(json.dumps(v,indent=2));t.replace(p)
def cmd(a):return subprocess.check_output(a,text=True).strip()
def priority_enabled():
 p=R/'design/priority_current_run_authorization.json'
 if not p.exists():return False
 v=json.loads(p.read_text())
 return v.get('enabled',False) and Path(v['analysis_root']).resolve()==R.resolve()
def choose_lane(c):
 return 'priority' if priority_enabled() and c['index']%2==0 else 'normal'
def routing(hours,lane='normal'):
 if lane=='priority' and priority_enabled():
  return ['--account=prio_coughlan','--qos=prio_coughlan','--partition=priority','--requeue','--open-mode=append']
 partitions='day,ycga,scavenge' if hours<=24 else 'ycga,week' if hours<=72 else 'week'
 return ['--account=coughlan','--qos=normal','--partition='+partitions,'--requeue','--open-mode=append']
def submit(kind,c,mem=None,hours=None):
 script={'simulation':'worker.sbatch','empirical':'empirical.sbatch','selection':'selection.sbatch'}[kind];mem=mem or (8 if kind=='empirical' else 64);hours=hours or (2 if kind=='empirical' else 23)
 job=cmd(['sbatch','--parsable',*routing(hours,choose_lane(c)),f'--array={c["index"]}',f'--mem={mem}G',f'--time={hours}:00:00',f'--output={R}/logs/{kind}_%A_%a.log',str(R/'software'/script)]).split(';')[0]
 return dict(job=f'{job}_{c["index"]}',index=c['index'],kind=kind,group=c['group'],replicate=c.get('replicate'),mem=mem,hours=hours)
def _submit_batch_lane(kind,batch,lane):
 if not batch:return {}
 script={'simulation':'worker.sbatch','empirical':'empirical.sbatch','selection':'selection.sbatch'}[kind]
 indices=sorted(c['index'] for c in batch);ranges=[];j=0
 while j<len(indices):
  if j+1==len(indices):ranges.append(str(indices[j]));break
  step=indices[j+1]-indices[j];k=j+1
  while k+1<len(indices) and indices[k+1]-indices[k]==step:k+=1
  ranges.append(f'{indices[j]}-{indices[k]}'+('' if step==1 else f':{step}'));j=k+1
 mem=8 if kind=='empirical' else 64;hours=2 if kind=='empirical' else 23
 job=cmd(['sbatch','--parsable',*routing(hours,lane),'--array='+','.join(ranges),f'--mem={mem}G',f'--time={hours}:00:00',f'--output={R}/logs/{kind}_%A_%a.log',str(R/'software'/script)]).split(';')[0]
 return {c['index']:dict(job=f'{job}_{c["index"]}',index=c['index'],kind=kind,group=c['group'],replicate=c.get('replicate'),mem=mem,hours=hours) for c in batch}
def submit_batch(kind,batch):
 result={}
 for lane in ['priority','normal']:
  own=[c for c in batch if choose_lane(c)==lane]
  if not own:continue
  records=_submit_batch_lane(kind,own,lane)
  # Commit every accepted lane before attempting the next, so a later rejection cannot orphan jobs.
  dispatch=json.loads((R/'design/dispatch.json').read_text())
  prefix='s' if kind=='selection' else 'e' if kind=='empirical' else ''
  for c in own:
   row=records[c['index']];row['routing_lane']=lane;dispatch[prefix+str(c['index'])]=row
  atomic(R/'design/dispatch.json',dispatch);result.update(records)
 return result
submit.batch=submit_batch
def completed(a):
 if a['kind']=='empirical':p=R/'empirical'/a['group']/f'rep_{a["replicate"]:03d}/metrics.json';return p.exists()
 if a['kind']=='selection':p=R/'selection/runs'/f'family_{a["index"]:05d}/status.json'
 else:p=R/'runs'/f'case_{a["index"]:05d}/status.json'
 return p.exists() and json.loads(p.read_text()).get('state')=='complete'
while not (R/'design/USER_STOPPED.json').exists():
 state=json.loads((R/'design/dispatch.json').read_text())
 manifest=R/'selection/cases.json';library=json.loads(manifest.read_text()) if manifest.exists() else []
 missing=[c for c in library if not c['group'].startswith('RETIRED') and 's'+str(c['index']) not in state]
 if missing:
  try:new=submit_batch('selection',missing)
  except subprocess.CalledProcessError as e:
   atomic(R/'results/submission_wait.json',dict(time=time.time(),reason='Scheduler submission rejected; preserve manifest and retry in60seconds',pending_cases=[c['index'] for c in missing],error=str(e)));time.sleep(60);continue
  for c in missing:state['s'+str(c['index'])]=new[c['index']]
  atomic(R/'design/dispatch.json',state)
 live=set(cmd(['squeue','-u','ps2327','-h','-r','-o','%i']).splitlines());done=0;held=[];totalgroup=collections.Counter();donegroup=collections.Counter()
 for key,a in state.items():
  totalgroup[a['group']]+=1
  if completed(a):done+=1;donegroup[a['group']]+=1;continue
  if a['job'] in live:continue
  raw=cmd(['sacct','-j',a['job'],'-n','-P','-o','JobID,State,ExitCode']);v=[x.split('|') for x in raw.splitlines() if x.split('|')[0]==a['job']]
  if not v:continue
  st=v[0][1].split()[0];mem=a['mem'];hours=a['hours']
  if st=='OUT_OF_MEMORY' and mem<256:mem*=2
  elif st=='TIMEOUT' and hours<168:hours=min(hours*2,168)
  elif st in ['PREEMPTED','NODE_FAIL']:pass
  elif st in ['RUNNING','PENDING','COMPLETING','CONFIGURING','REQUEUED']:continue
  else:held.append(dict(case=key,job=a['job'],state=st));continue
  new=submit(a['kind'],a,mem,hours);new['previous']=a;state[key]=new;atomic(R/'design/dispatch.json',state)
 atomic(R/'results/status.json',dict(completed=done,total=len(state),held=held,group_completed=dict(donegroup),group_total=dict(totalgroup),updated=time.time(),Q_by_group={c['group']:c['Q'] for c in json.loads((R/'design/configs.json').read_text()).values()},groups=6,tracks=['G','H']))
 ready={g:n for g,n in totalgroup.items() if donegroup[g]==n}
 extend_ready=False
 for g in {c['group'] for c in library if not c['group'].startswith('RETIRED')}:
  own=[c for c in library if c['group']==g]
  bench=[c for c in own if c.get('initial_truth_check')]
  if len(own)<500 and len(bench)==20:
   n_complete=0
   for c in bench:
    p=R/'selection/runs'/f'family_{c["index"]:05d}/status.json'
    n_complete += int(p.exists() and json.loads(p.read_text()).get('state')=='complete')
   extend_ready |= n_complete>=3
 if (ready!=reported and ready) or extend_ready:
  subprocess.run([str(PY),str(R/'software/repair_G_observations.py')],check=True)
  subprocess.run([str(PY),str(R/'software/summarize.py')],check=True)
  try:added=advance(submit)
  except subprocess.CalledProcessError as e:
   atomic(R/'results/submission_wait.json',dict(time=time.time(),reason='Scheduler rejected dependent-stage submission; retry preserved cases in60seconds',error=str(e)));time.sleep(60);continue
  reported=ready
  if added:continue
 if done==len(state):
  atomic(R/'results/workflow_idle.json',dict(time=time.time(),reason='All dispatched stages complete; inspect best_models and stage_status for inadequate models or completed libraries'))
  note='\n\nSix-group Q20 G/H grid and currently released dependent stages completed. Model ranking, independent confirmation and any selection release are recorded under `selection_scans/slim_six_groups_GH_structure_Q20_20261117/results/`; an idle workflow does not mean every group passed adequacy.\n'
  for p in [B/'43_hardsoft_colonization_hypotheses.md',B/'20_current_chapter_results_summary.md']:
   with p.open('a') as f:f.write(note)
  break
 if time.time()-start>21*3600:
  j=cmd(['sbatch','--parsable',str(R/'software/monitor.sbatch')]);atomic(R/'design/monitor_renewal.json',dict(job=j));break
 time.sleep(60)
