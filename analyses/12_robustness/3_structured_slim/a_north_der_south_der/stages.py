from pathlib import Path
import json,subprocess,hashlib
import pandas as pd
R=Path(__file__).resolve().parent.parent

def advance(submit):
 p=R/'results/best_models.tsv'
 if not p.exists() or p.stat().st_size<5:return False
 T=pd.read_csv(p,sep='\t');configs=json.loads((R/'design/configs.json').read_text());C=json.loads((R/'design/cases.json').read_text());E=json.loads((R/'design/empirical_cases.json').read_text());state=json.loads((R/'design/dispatch.json').read_text());records=[];added=False
 for row in T.to_dict('records'):
  g=row['group'];v=row['variant'];conf=[c for c in C if c['group']==g and c['role']=='confirmation'];record=dict(group=g,variant=v,preliminary_acceptable=bool(row['preliminary_acceptable']))
  policy_path=R/'design/selection_best_available_authorization.json'
  policy=json.loads(policy_path.read_text()) if policy_path.exists() else {}
  if policy.get('enabled') and g in policy['groups']:
   audit=R/'design/selection_audit_QA.json'
   assert audit.exists() and json.loads(audit.read_text()).get('passed')
   assert json.loads(audit.read_text())['sampler_sha256']==hashlib.sha256((R/'software/selected_branch.slim').read_bytes()).hexdigest()
   selected=R/'selection';selected.mkdir(exist_ok=True);manifest=selected/'cases.json';library=json.loads(manifest.read_text()) if manifest.exists() else [];existing=[c for c in library if c['group']==g]
   if not existing:
    config=configs[v];frozen=dict(config=config,config_sha256=hashlib.sha256(json.dumps(config,sort_keys=True).encode()).hexdigest(),neutral_confirmation_n=int(row.get('confirmation_n',0)),neutral_confirmation_pass=bool(row.get('confirmation_pass',False)),fit_pass=bool(row.get('fit_pass',False)),heldout_pass=bool(row.get('heldout_pass',False)),user_authorized_best_available=True,user_authorization_sha256=hashlib.sha256(policy_path.read_bytes()).hexdigest(),scientific_interpretation='Conditional on best available neutral background; documented residual mismatches remain')
    (selected/f'{g}.frozen.json').write_text(json.dumps(frozen,indent=2));seedbase=1300000000+policy['groups'].index(g)*1000000
    for j in range(20):
     c=dict(index=len(library),group=g,variant=v,family=j,role='library_train',initial_truth_check=True,seed=seedbase+j*1009);library.append(c);manifest.write_text(json.dumps(library,indent=2));state['s'+str(c['index'])]=submit('selection',c);(R/'design/dispatch.json').write_text(json.dumps(state,indent=2))
    added=True;record['state']='user_authorized_best_available_selection_first20_of500_submitted'
   else:
    from selection_stage import extend_after_truth_benchmark
    new,description=extend_after_truth_benchmark(g,library,state,submit);added |= new;record['state']=description
   record['neutral_adequacy_waived_by_user']=True;records.append(record);continue
  if not row['preliminary_acceptable']:record['state']='best_available_but_inadequate_no_selection';records.append(record);continue
  if not conf:
   seedbase=800000000+sorted(set(c['group'] for c in C)).index(g)*1000000
   for j in range(100):
    c=dict(index=len(C),variant=v,group=g,replicate=1000+j,seed=seedbase+j*1009,role='confirmation');C.append(c);(R/'design/cases.json').write_text(json.dumps(C,indent=2));state[str(c['index'])]=submit('simulation',c);(R/'design/dispatch.json').write_text(json.dumps(state,indent=2))
    e=dict(index=len(E),group=g,replicate=c['replicate'],seed=c['seed'],role='confirmation');E.append(e);(R/'design/empirical_cases.json').write_text(json.dumps(E,indent=2));state['e'+str(e['index'])]=submit('empirical',e);(R/'design/dispatch.json').write_text(json.dumps(state,indent=2))
   added=True;record['state']='independent_100_neutral_confirmation_submitted'
  elif row['confirmation_n']<100:record['state']='independent_neutral_confirmation_running'
  elif not all((R/'runs'/f'case_{c["index"]:05d}/status.json').exists() and json.loads((R/'runs'/f'case_{c["index"]:05d}/status.json').read_text()).get('state')=='complete' for c in conf):record['state']='independent_neutral_confirmation_running'
  elif not all((R/'empirical'/g/f'rep_{c["replicate"]:03d}/metrics.json').exists() for c in conf):record['state']='empirical_confirmation_phasing_running'
  elif not row['confirmation_pass']:record['state']='independent_neutral_confirmation_failed_no_selection'
  else:
   audit=R/'design/selection_audit_QA.json'
   if not audit.exists() or not json.loads(audit.read_text()).get('passed') or json.loads(audit.read_text()).get('sampler_sha256')!=hashlib.sha256((R/'software/selected_branch.slim').read_bytes()).hexdigest():record['state']='selection_code_audit_pending';records.append(record);continue
   selected=R/'selection';selected.mkdir(exist_ok=True);manifest=selected/'cases.json';S=json.loads(manifest.read_text()) if manifest.exists() else [];existing=[c for c in S if c['group']==g]
   if not existing:
    # Same frozen biological config for all selected and neutral descendants.
    config=configs[v];frozen=dict(config=config,config_sha256=hashlib.sha256(json.dumps(config,sort_keys=True).encode()).hexdigest(),neutral_confirmation_n=100,neutral_confirmation_pass=True)
    (selected/f'{g}.frozen.json').write_text(json.dumps(frozen,indent=2))
    for j in range(20):
     c=dict(index=len(S),group=g,variant=v,family=j,role='selection_truth_benchmark',seed=1100000000+sorted(set(x['group'] for x in C)).index(g)*1000000+j*1009);S.append(c);manifest.write_text(json.dumps(S,indent=2));state['s'+str(c['index'])]=submit('selection',c);(R/'design/dispatch.json').write_text(json.dumps(state,indent=2))
    manifest.write_text(json.dumps(S,indent=2));added=True;record['state']='neutral_accepted_selection_truth_benchmark_submitted'
   else:
    from selection_stage import extend_after_truth_benchmark
    new,description=extend_after_truth_benchmark(g,S,state,submit);added |= new;record['state']=description
  records.append(record)
 (R/'design/cases.json').write_text(json.dumps(C,indent=2));(R/'design/empirical_cases.json').write_text(json.dumps(E,indent=2));(R/'design/dispatch.json').write_text(json.dumps(state,indent=2));(R/'results/stage_status.json').write_text(json.dumps(records,indent=2));return added
