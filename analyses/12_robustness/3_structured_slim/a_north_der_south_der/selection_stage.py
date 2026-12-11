from pathlib import Path
import json,numpy as np,pandas as pd
R=Path(__file__).resolve().parent.parent;SROOT=R/'selection';CLASSES=['NEUTRAL','HARD','SOFT']
def extend_after_truth_benchmark(g,cases,state,submit):
 own=[c for c in cases if c['group']==g];bench=[c for c in own if c['role']=='selection_truth_benchmark' or c.get('initial_truth_check',False)];prod=[c for c in own if c['role'].startswith('library_')]
 if len(prod)<500:
  if len(bench)!=20:return False,'selection_truth_benchmark_incomplete'
  completed_bench=[]
  for c in bench:
   p=SROOT/'runs'/f'family_{c["index"]:05d}/status.json'
   if p.exists() and json.loads(p.read_text()).get('state')=='complete':completed_bench.append(c)
  if len(completed_bench)<3:return False,'awaiting_three_complete_initial_families_for_implementation_QA'
  rows=[]
  for c in completed_bench:
   root=SROOT/'runs'/f'family_{c["index"]:05d}';status=root/'status.json'
   if not status.exists() or json.loads(status.read_text()).get('state')!='complete':return False,'selection_truth_benchmark_running'
   for cls in CLASSES:
    v=json.loads((root/cls/'status.json').read_text());assert v['state']=='complete';ev=v['events'];passed=True
    if cls!='NEUTRAL':passed=int(ev['fix_tick'])>int(ev['selection_start_tick']) and float(ev['final_target_frequency'])==1 and (int(ev['fix_tick'])-int(ev['selection_start_tick']))>0
    rows.append(dict(group=g,family=c['index'],cls=cls,truth_pass=passed,s=v['s_genic_unscaled'],f0=v['f0_requested'],f0_realized=float(ev['f0_realized']) if ev else None,tau_requested=v['tau_requested_generations'],tau_realized=v['tau_realized_generations'],attempts=int(ev['attempts']) if ev else 1,origin_age=(int(json.loads((root/'parameters_marker.json').read_text())['end_tick'])-int(ev['selected_origin_tick']))*v['Q'] if ev and (root/'parameters_marker.json').exists() else None))
  frozen=json.loads((SROOT/f'{g}.frozen.json').read_text());contract=frozen['config']['contract']
  for c in completed_bench:
   root=SROOT/'runs'/f'family_{c["index"]:05d}';end=json.loads((root/'parameters_marker.json').read_text())['end_tick']
   for cls in CLASSES:
    v=json.loads((root/cls/'status.json').read_text());assert v['config_sha256']==frozen['config_sha256'];assert 0<=v['tau_realized_generations']<=contract['fixation_age_generations_uniform'][1]
    if cls!='NEUTRAL':
     assert contract['s_log_uniform'][0]<=v['s_genic_unscaled']<=contract['s_log_uniform'][1];assert (end-int(v['events']['fix_tick']))*v['Q']==v['tau_realized_generations'];assert v['subwindow']==5 if cls in ['HARD','SOFT'] else v['subwindow']!=5
    if 'SOFT' in cls:
     assert contract['standing_f0_uniform']['band05'][0]<=v['f0_requested']<=contract['standing_f0_uniform']['band05'][1]
     ev=v['events'];assert int(ev['selected_origin_tick'])<int(ev['selection_start_tick'])
     assert ev['selection_start_tick']==ev['onset_tick']
     assert abs(int(ev['standing_realized_copies'])-int(ev['standing_target_copies']))<=1
     assert v.get('standing_implementation')=='existing_neutral_variant_copy_count_matched'
  T=pd.DataFrame(rows);(SROOT/'results').mkdir(exist_ok=True);T.to_csv(SROOT/'results'/f'{g}_truth_benchmark.tsv',sep='\t',index=False)
  if not T.truth_pass.all():return False,'selection_truth_benchmark_failed_no_production'
  # Resource estimate is reported from actual completed histories,never from requested walltime.
  times=[]
  for c in completed_bench:
   family=SROOT/'runs'/f'family_{c["index"]:05d}';v=json.loads((family/'status.json').read_text());times.append(dict(group=g,family=c['index'],restart_wall_hours=v.get('restart_elapsed_seconds',np.nan)/3600,shared_ladder_hours=json.loads((family/'neutral_ladder/timing.json').read_text())['native_seconds']/3600 if (family/'neutral_ladder/timing.json').exists() else np.nan))
  timing=pd.DataFrame(times);timing.to_csv(SROOT/'results'/f'{g}_benchmark_runtime.tsv',sep='\t',index=False)
  (SROOT/'results'/f'{g}_runtime_estimate.json').write_text(json.dumps(dict(completed_initial_families=len(completed_bench),initial_families_total=20,unfinished_initial_retained=True,estimate_is_completion_censored=True,median_family_hours=float(timing.restart_wall_hours.median()),p95_family_hours=float(timing.restart_wall_hours.quantile(.95)),projected500_family_hours_at32_concurrent=float(timing.restart_wall_hours.median()*500/32),assumptions='Restart walltimes may reuse prior completed neutral and pilot/attempt work;32workers is an illustration,not a concurrency cap;queued time and future resource availability excluded'),indent=2))
  # Completed histories establish implementation QA; all slow initial cases remain in the full500.
  allgroups=sorted({x['group'] for x in json.loads((R/'design/cases.json').read_text())});seedbase=1300000000+allgroups.index(g)*1000000
  batch=[]
  for j in range(len(prod),500):
   c=dict(index=len(cases),group=g,variant=own[0]['variant'],family=j,role='library_train' if j<400 else 'library_heldout',seed=seedbase+j*1009);cases.append(c);batch.append(c)
  (SROOT/'cases.json').write_text(json.dumps(cases,indent=2))
  submissions=submit.batch('selection',batch)
  for c in batch:state['s'+str(c['index'])]=submissions[c['index']]
  (R/'design/dispatch.json').write_text(json.dumps(state,indent=2))
  return True,'completed_initial_histories_checked_full500_dispatched_slow_initial_cases_retained'
 if len(prod)!=500:return False,'selection_library_dispatch_incomplete'
 for c in prod:
  p=SROOT/'runs'/f'family_{c["index"]:05d}/status.json'
  if not p.exists() or json.loads(p.read_text()).get('state')!='complete':return False,'selection_library_running'
 finalize_library(g,prod);return False,'selection_library_and_heldout_G_H_validation_complete'

def finalize_library(g,cases):
 out=SROOT/'results';out.mkdir(exist_ok=True)
 if (out/f'{g}_completion.json').exists():return
 rows=[]
 frozen=json.loads((SROOT/f'{g}.frozen.json').read_text());contract=frozen['config']['contract']
 for c in cases:
  for cls in CLASSES:
   root=SROOT/'runs'/f'family_{c["index"]:05d}'/cls
   native=json.loads((root/'status.json').read_text());assert native['state']=='complete'
   assert native['config_sha256']==frozen['config_sha256']
   if cls!='NEUTRAL':
    ev=native['events'];assert float(ev['final_target_frequency'])==1 and int(ev['fix_tick'])>int(ev['selection_start_tick'])
    assert 250000<=int(ev['selected_position'])<300000
    assert 0<=native['tau_realized_generations']<=contract['fixation_age_generations_uniform'][1]
    assert contract['s_log_uniform'][0]<=native['s_genic_unscaled']<=contract['s_log_uniform'][1]
    if cls=='HARD':assert ev['onset_tick']==ev['selection_start_tick']
    else:
     assert native.get('standing_implementation')=='existing_neutral_variant_copy_count_matched'
     assert int(ev['selected_origin_tick'])<int(ev['selection_start_tick'])
     assert abs(int(ev['standing_realized_copies'])-int(ev['standing_target_copies']))<=1
     assert contract['standing_f0_uniform']['band05'][0]<=native['f0_requested']<=contract['standing_f0_uniform']['band05'][1]
   record=dict(group=g,family=c['index'],role=c['role'],cls=cls)
   for track,name,level,ratio in [('G','unphased_windows.tsv.gz','G12','G2G1'),('H','haplotype_windows.tsv.gz','H12','H2H1')]:
    T=pd.read_csv(root/name,sep='\t');T=T[((T.start+T.end)/2>=250000)&((T.start+T.end)/2<300000)]
    if len(T):p=T.loc[T[level].idxmax()];record[track+'_peak']=float(p[level]);record[track+'_ratio']=float(p[ratio])
    else:record[track+'_peak']=np.nan;record[track+'_ratio']=np.nan
   rows.append(record)
 T=pd.DataFrame(rows);T.to_csv(out/f'{g}_library_peak_features.tsv',sep='\t',index=False);summary=[];pred=[]
 for track in ['G','H']:
  x=track+'_peak';y=track+'_ratio';train=T[T.role=='library_train'];test=T[T.role=='library_heldout'];cut=train[train.cls=='NEUTRAL'][x].quantile(.95)
  hard=train[train.cls=='HARD'][[x,y]].dropna().values;soft=train[train.cls=='SOFT'][[x,y]].dropna().values
  for _,v in test.iterrows():
   p=np.array([v[x],v[y]]);nh=int(np.sum(np.linalg.norm(hard-p,axis=1)<=.1));ns=int(np.sum(np.linalg.norm(soft-p,axis=1)<=.1));peak=bool(v[x]>cut);bf=nh/ns if ns else np.inf if nh else np.nan
   call='unscorable' if not np.isfinite(p).all() else 'neutral_like' if not peak else 'unsupported' if nh+ns<10 else 'hard' if bf>=3 else 'soft' if bf<=1/3 else 'ambiguous'
   pred.append(dict(group=g,track=track,family=v.family,true_class=v.cls,peak=peak,neutral_p95=cut,peak_value=v[x],hard_soft_score=float(np.log((nh+.5)/(ns+.5))),hard_neighbors=nh,soft_neighbors=ns,BF_hard_soft=bf,prediction=call))
 P=pd.DataFrame(pred);P.to_csv(out/f'{g}_heldout_predictions_G_H.tsv',sep='\t',index=False)
 for (track,cls),p in P.groupby(['track','true_class']):
  summary.append(dict(group=g,track=track,true_class=cls,n=len(p),n_scorable=int((p.prediction!='unscorable').sum()),peak_rate=p.peak.mean(),hard_fraction=(p.prediction=='hard').mean(),soft_fraction=(p.prediction=='soft').mean(),ambiguous_fraction=p.prediction.isin(['ambiguous','unsupported']).mean(),neutral_like_fraction=(p.prediction=='neutral_like').mean(),unscorable_fraction=(p.prediction=='unscorable').mean()))
 pd.DataFrame(summary).to_csv(out/f'{g}_heldout_performance_G_H.tsv',sep='\t',index=False)
 from scipy.stats import rankdata
 auc=[]
 for track,part in P.groupby('track'):
  for task,truth,score in [('selection_vs_neutral',{'HARD':1,'SOFT':1,'NEUTRAL':0},'peak_value'),('hard_vs_soft',{'HARD':1,'SOFT':0},'hard_soft_score')]:
   q=part[part.true_class.isin(truth)&(part.prediction!='unscorable')];y=q.true_class.map(truth).values;x=q[score].values;n1=int(y.sum());n0=len(y)-n1;value=(rankdata(x)[y==1].sum()-n1*(n1+1)/2)/(n1*n0) if n1 and n0 else np.nan;auc.append(dict(group=g,track=track,task=task,AUC=value,n_positive=n1,n_negative=n0))
 pd.DataFrame(auc).to_csv(out/f'{g}_heldout_AUC_G_H.tsv',sep='\t',index=False)
 (out/f'{g}_completion.json').write_text(json.dumps(dict(group=g,production_families=500,classes=CLASSES,training_families=400,heldout_families=100,empirical_classification_started=False,method='Separate G/H Garud/Harris distance0.1 counts,balanced hard/soft references,BF3/1/3;neutral peak threshold from training neutral p95',conditional_model=True,not_publication_adequacy_guarantee=True),indent=2))
 note=f'\n\nSelection library completed for {g}:500families x five classes,400training/100held-out families. G/H performance and AUC tables:selection_scans/slim_six_groups_GH_structure_Q20_20261117/selection/results/{g}_heldout_performance_G_H.tsv and {g}_heldout_AUC_G_H.tsv. This is conditional on the user-authorized best-available background;neutral mismatches remain documented. Empirical peak classification has not been released automatically.\n'
 for md in [R/'README.md',R.parent.parent/'43_hardsoft_colonization_hypotheses.md',R.parent.parent/'20_current_chapter_results_summary.md']:
  with md.open('a') as f:f.write(note)


