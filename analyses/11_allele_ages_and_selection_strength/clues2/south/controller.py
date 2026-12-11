"""Native North CLUES2 pipeline extended to the two remaining pairs."""
from pathlib import Path
import sys,os,json,time,fcntl,traceback,collections
ROOT=Path(__file__).resolve().parents[1];B=ROOT.parents[1]
sys.path.insert(0,str(ROOT/'software'));import resource_helpers as h

def audit(i):
 m=h.module('cscl_audit',ROOT/'software/audit_candidates.py');m.main();cfg=h.read(ROOT/'design/contract.json');selected=h.read(ROOT/'design/selected_markers.json');cases=[]
 for q in selected:
  q['seed']=(cfg['seed']+int(q['position1'])+int(q['chrom'].split('_')[-1])*1000003+(0 if q['target']=='anc' else 71))%2147483646+1
  if not q['focal_fixed']:
   for model,p in [('constant',1),('two_epoch',2)]:cases.append(dict(q,case_id=len(cases)+1,model=model,parameters=p))
 h.write(ROOT/'design/selected_markers.json',selected);h.write(ROOT/'design/cases.json',cases)
 first=[]
 for t in ['anc','der']:
  for c in ['hard','soft']:
   ids=[q['marker_id'] for q in selected if not q['focal_fixed'] and q['target']==t and q['diploshic_class']==c]
   if ids:first.append(ids[0])
 h.write(ROOT/'design/prepare_release.json',dict(first=first,ids=[q['marker_id'] for q in selected if not q['focal_fixed']]))
 return h.read(ROOT/'results/audit_completion.json')

def background(stage,i):
 m=h.module('cscl_background',ROOT/'software/native_background.py');getattr(m,stage)(i)
 if stage=='subtree':p=ROOT/'raw'/('anc' if i<=14 else 'der')/f'chr{(i-1)%14+1}/completion.json'
 else:p=ROOT/'coalescence'/('anc' if i==1 else 'der')/'completion.json'
 return h.read(p)

def selection():
 m=h.module('cscl_selection',ROOT/'software/native_selection.py');m.update_docs=lambda *a:None;return m

def run_stage(stage,i):
 if stage=='audit':return audit(i)
 if stage in ['subtree','coalescence']:return background(stage,i)
 if stage in ['prepare','fit']:
  getattr(selection(),stage)(i);return None
 if stage=='selection_report':
  selection().report();build_trajectories();return h.read(ROOT/'results/selection_completion.json')
 if stage=='trajectory_fixture':
  m=h.module('cscl_trajectory',ROOT/'software/trajectory.py');m.fixtures();return h.read(ROOT/'design/native_parity_checks.json')
 if stage=='trajectory':
  m=h.module('cscl_trajectory',ROOT/'software/trajectory.py');m.run(i);return None
 if stage=='trajectory_report':
  m=h.module('cscl_trajectory_report',ROOT/'software/trajectory_report.py');m.update_docs=lambda *a:None;original=h.cases;h.cases=lambda:h.read(ROOT/'design/trajectory_cases.json')
  try:m.main()
  finally:h.cases=original
  r=h.read(ROOT/'results/trajectory_completion.json');h.write(ROOT/'results/completion.json',r);return r
 raise ValueError(stage)

def build_trajectories():
 if (ROOT/'design/trajectory_cases.json').exists():return
 comparisons=h.rows(ROOT/'results/epoch_model_comparison.tsv');by=collections.defaultdict(dict)
 for c in h.cases():by[c['marker_id']][c['model']]=c
 cases=[]
 for v in comparisons:
  if v['state']!='complete':continue
  marker_id=int(v['marker_id']);c=by[marker_id][v['preferred_model']];p=h.directory('fit',c['case_id'])/'completion.json';z=h.read(p);vals=list(map(float,z['optimizer']['selection']));assert len(vals)==c['parameters']
  cases.append(dict(c,case_id=len(cases)+1,preferred_model=v['preferred_model'],selection=vals,source_fit=str(p),source_fit_sha256=h.digest(p),source_preparation=z['source_preparation'],parent_logLR=float(z['inference']['logLR']),preferred_fit_flags=z['flags'],both_model_flags=v.get('flags',''),weak_AIC_separation=v['weak_AIC_separation'],delta_AIC_constant_minus_two=float(v['delta_AIC_constant_minus_two'])))
 h.write(ROOT/'design/trajectory_cases.json',cases)

def tick():
 h.ensure('audit',[1]);h.ensure('subtree',list(range(1,29)))
 for targetid,ids in [(1,list(range(1,15))),(2,list(range(15,29)))]:
  if all(h.done('subtree',i) for i in ids):h.ensure('coalescence',[targetid])
 if h.done('audit',1) and all(h.done('coalescence',i) for i in [1,2]):
  release=h.read(ROOT/'design/prepare_release.json');first=release['first']
  if h.ensure('prepare',first):h.ensure('prepare',release['ids'])
  available=[]
  for c in h.cases():
   if not h.done('prepare',c['marker_id']):continue
   p=h.read(h.directory('prepare',c['marker_id'])/'completion.json')
   if p['state']=='complete':available.append(c['case_id'])
   elif not h.done('fit',c['case_id']):h.write(h.directory('fit',c['case_id'])/'completion.json',dict(state='not_estimable',case=c,reason=p.get('reason',p['state']),scheduler_skipped_unusable_input=True))
  if available:h.ensure('fit',available)
  if all(h.done('fit',c['case_id']) for c in h.cases()) and all(h.done('prepare',i) for i in release['ids']):h.ensure('selection_report',[1])
 if h.done('selection_report',1):
  cc=h.read(ROOT/'design/trajectory_cases.json')
  if cc and h.ensure('trajectory_fixture',[1]):
   assert h.read(ROOT/'design/native_parity_checks.json')['passed'];first=[c['case_id'] for c in cc[:2]]
   if h.ensure('trajectory',first):
    errors=[]
    for i in first:
     q=h.read(h.directory('trajectory',i)/'completion.json')
     if q['logLR_parity_error']>5.1e-5:errors.append([i,'frozen_likelihood_parity'])
     if abs(q['inferred_generation1_mean']-q['observed_present_frequency'])>.05:errors.append([i,'near_present_frequency_review'])
     if not q['frequency_conditioning_preserved'] or not q['time1_is_not_present']:errors.append([i,'time_or_conditioning'])
    h.write(ROOT/'results/production_preflight.json',dict(passed=not errors,cases=first,issues=errors,time=time.time()))
    if errors:h.write(ROOT/'results/REVIEW_REQUIRED.json',dict(reason='production_preflight',issues=errors,time=time.time()))
    elif h.ensure('trajectory',[c['case_id'] for c in cc]):h.ensure('trajectory_report',[1])
 h.write(ROOT/'results/status.json',dict(state='running' if not (ROOT/'results/completion.json').exists() else 'figures_complete_visual_QA_pending',time=time.time(),monitor=os.environ.get('SLURM_JOB_ID'),completed={s:sum(p.parent.name[len(s)+1:].isdigit() for p in (ROOT/'runs').glob(s+'_*/completion.json')) for s in ['audit','subtree','coalescence','prepare','fit','selection_report','trajectory_fixture','trajectory','trajectory_report']},concurrency_cap=None))
 update_docs()

def update_docs():
 pair=h.read(ROOT/'design/contract.json')['pair'];a=ROOT/'results/audit_completion.json';audit=h.read(a) if a.exists() else {};stat=ROOT/'results/status.json';status=h.read(stat) if stat.exists() else {}
 marker='CLUES2_'+pair.upper()+'_NORTH_PIPELINE_EXTENSION_20261111'
 text='## '+pair.title()+' CLUES2 extension following the current North workflow, 11 November 2026\n\n'
 text+='User authorized selection-coefficient estimation and allele-frequency trajectories for current own-group 50-kb hard/soft windows, retaining 550-kb contexts for marker ascertainment. Root `'+str(ROOT.relative_to(B))+'/`. Existing paired Relate, classifiers and North results remain unchanged; stopped huge CLUES and other explicit stops remain stopped.\n\n'
 text+='Use matching pair-only phases and original called-genotype parity from the completed Coast/South Relate extension, Porch-polarized derived alleles and constant4cM/Mb input map. Extract each focal population’s chromosome subtrees from paired whole-chromosome genealogies, verify sample/tip order, recompute distances from the original all-base polarized callable mask, canonicalize author mutation columns and run native focal-only EstimatePopulationSize for ten iterations with32CPUs. This follows North exactly; it does not fit explicit migration or impose FSC/moments split or epoch histories. Subtree extraction avoids new whole-genome RelateAll. Native background module retains historical unused functions; only its adapted subtree/coalescence functions are called.\n\n'
 text+='Candidate ascertainment mirrors North: retain positive finite native group-iSAFE scores, >=90% called diploids in both groups, observed focal derived frequency>=0.5 and focal-minus-paired frequency>=0.20; take highest native rank among passing retained top20. Adaptive donors and source MaxFreq<0.95 are preserved. Do not substitute FST/highest-frequency/age-favoured markers. Fixed primaries and no-eligible windows retain reasons. At the selected site sample200branch histories, burn100, thin5 to20; prune both tips of every missing original focal diploid, verify carrier states and coalescence-age/distance preservation, and condition CLUES on the same called tips and their observed frequency. Mapping requiring allele-state edits remains not estimable.\n\n'
 text+='Fit native constant selection over0–50,000generations versus two freely estimated epochs0–20,000and20,000–50,000; older s is not fixed neutral. Mutation1.5e-8/bp/generation, generation1year, h0.5, df450, signed |s|<=0.1 and native approximate95% normal intervals match North. Start with author optimizer; only actual nonconvergence triggers the same native-likelihood tighter refinement. Preserve all warnings and attempts. Compare matched-data relative AIC=2k−2logLR, with k1or2. Primary group comparisons consistently retain the two-epoch coefficients; trajectory reconstruction uses the AIC-preferred fit and exact full-precision MLE. No new coefficient optimization or coefficient/model-uncertainty integration occurs during trajectories. Streaming tree-mixture sums must match native likelihood/trajectory fixtures and per-marker frozen logLR; checkpoints retain exact work. Generation0 is observed conditioning frequency without an invented interval; first native trajectory column is generation1.\n\n'
 text+='Automatic stages: candidate audit and focal subtrees → focal coalescence → called-tip preparations → both native fits → coefficient/AIC/group tables → streaming/native fixtures and initial production checks → all eligible trajectories → R summary/individual-atlas plots. Same-case/seed memory-only/time-only/preemption recovery, expanded sacct array accounting, renewed monitors, no artificial concurrency cap. Code errors and explicit user cancellations are held. Final exports require rendered alignment, glyph/collision checks and human visual QA; scientific completion does not assert final visual review.\n\n'
 if audit:
  text+='Candidate audit complete: '+str(audit['source_windows'])+' target windows; '+str(audit['selected_primary_markers'])+' selected primary markers, '+str(audit['fixed_primary_markers'])+' fixed and '+str(audit['segregating_primary_markers'])+' segregating; '+str(audit['no_eligible_candidate'])+' windows have no eligible candidate. These counts precede genealogy compatibility and are not successful CLUES fits.\n\n'
 text+='Current status record: `results/status.json`: '+str(status.get('state','running'))+'; completed stages '+str(status.get('completed',{}))+'. Selection completion: '+str((ROOT/'results/selection_completion.json').exists())+'; trajectory completion: '+str((ROOT/'results/trajectory_completion.json').exists())+'. Authoritative dynamically updated records remain in the root’s results directory.\n\n'
 text+='Interpretation: candidate-linked allele-specific recent selection, not confirmed causal alleles, mutation ages or selection-onset dates. Native intervals and reconstructed frequencies are conditional; uncertain phase, genealogy, reference demography and AIC model choice are not fully integrated. Ordinary focal CLUES is not a joint migration model. Marker ascertainment, unavailable histories, overlapping contexts and unequal classifier performance limit across-group conclusions. Sources reused from North: [CLUES2 author code](https://github.com/avaughn271/CLUES2), [Vaughn & Nielsen fixed-epoch example](https://nielsen-lab.github.io/pdfs/papers/clues2.pdf), [iSAFE](https://pmc.ncbi.nlm.nih.gov/articles/PMC6231406/), [Relate](https://myersgroup.github.io/relate/). Ascertainment, called-tip matching and exact streaming I/O are documented project adaptations.\n'
 (ROOT/'README.md').write_text(text);h.write(ROOT/'design/figure_contract.json',dict(backend='R',question='How do recent reconstructed derived-allele frequencies differ between hard and soft windows in each focal group?',archetype='quantitative grid',summary='One ancestral/derived panel per pair, every eligible marker retained, thin markermeans plus classmedian/IQR, observedfrequency0,epochboundary20k',atlas='Everymarker with conditional pointwise95%frequencyinterval, exactfit flags and observedfrequency',interpretation='No proven hard/soft trajectory difference claimed before results; conditional on AIC-selected exactMLE',exports=['PDF','SVG','PNG300','TIFF600'],glyph_floor_pt=5,alignment_tolerance_pt=1.5,visual_QA_required=True))
 with (B/'.pairwise_demography_docs.lock').open('a') as f:
  fcntl.flock(f,fcntl.LOCK_EX)
  section='<!-- '+marker+' -->\n'+text+'\n<!-- /'+marker+' -->'
  for name in ['36_CLUES2_allele_trajectory_analysis_plan.md','20_current_chapter_results_summary.md','AGENTS.md']:
   p=B/name;s=p.read_text();start='<!-- '+marker+' -->';end='<!-- /'+marker+' -->'
   if start in s:
    i=s.index(start);j=s.index(end,i)+len(end);s=s[:i]+section+s[j:]
   else:s+='\n\n'+section+'\n'
   tmp=p.with_name(p.name+f'.cscl{pair}.tmp');tmp.write_text(s);tmp.replace(p)

def monitor():
 start=time.monotonic()
 while not h.stopped():
  if (ROOT/'results/completion.json').exists():return
  try:
   with (ROOT/'design/controller.lock').open('a') as f:
    try:fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:time.sleep(5);continue
    tick()
  except Exception as e:h.append(ROOT/'results/monitor_errors.jsonl',dict(time=time.time(),error=repr(e),traceback=traceback.format_exc()))
  if time.monotonic()-start>21*3600:h.launch_monitor(os.environ.get('SLURM_JOB_ID'));return
  time.sleep(45)

if __name__=='__main__':
 h.verify();assert not h.stopped();stage=sys.argv[1]
 if stage=='monitor':monitor()
 elif stage=='launch':tick();print(h.launch_monitor())
 else:
  i=int(sys.argv[2]);out=h.directory(stage,i);out.mkdir(parents=True,exist_ok=True)
  if stage=='trajectory':
   # trajectory.run owns this case's writer lock; do not acquire it twice.
   run_stage(stage,i)
  else:
   with (out/'writer.lock').open('a') as f:
    fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if not h.done(stage,i):
     q=run_stage(stage,i)
     if q is not None:h.write(out/'completion.json',q)
     if stage in ['audit','coalescence','selection_report','trajectory_report']:update_docs()
