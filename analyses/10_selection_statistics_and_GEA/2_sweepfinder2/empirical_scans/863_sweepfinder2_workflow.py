#!/usr/bin/env python3
"""Persistent six-group production scan and simulation-calibrated paired comparison."""
from pathlib import Path
import os,sys,json,csv,gzip,subprocess,shutil,importlib.util,time,fcntl,hashlib
import numpy as np
BASE=Path(os.environ.get('CH4_BASE',Path.cwd())).resolve();ROOT=BASE/'selection_scans/sweepfinder2_six_groups_20261026';PY=BASE/'tools/slim_candidate_env/bin/python';SF=BASE/'tools/SweepFinder2/SweepFinder2'
def write(p,v):
 p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_name(p.name+'.tmp');tmp.write_text(json.dumps(v,indent=2)+'\n');tmp.replace(p)
def table(p,rr):
 p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('w') as f:w=csv.DictWriter(f,fieldnames=list(rr[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rr)
def cfg():return json.loads((ROOT/'design/config.json').read_text())
def batch(name,command,array=None,dep=None,mem=8,hours=24,long=False,begin=None):
 for d in ['software','logs']:(ROOT/d).mkdir(parents=True,exist_ok=True)
 path=ROOT/'software'/f'{name}.sbatch';path.write_text(f'''#!/bin/bash
#SBATCH --job-name=sf2_{name}
#SBATCH --partition={'week,ycga_long' if long else 'day,ycga'}
#SBATCH --cpus-per-task=1
#SBATCH --mem={mem}G
#SBATCH --time={hours:02d}:00:00
set -euo pipefail
export CH4_BASE={BASE}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$CH4_BASE"
{command}
''');args=['sbatch','--parsable','--output='+str(ROOT/'logs'/f'{name}_%A_%a.out'),'--error='+str(ROOT/'logs'/f'{name}_%A_%a.err')]
 if array:args+=['--array='+array]
 if dep:args+=['--dependency=afterany:'+dep]
 if begin:args+=['--begin='+begin]
 return subprocess.check_output(args+[str(path)],text=True).strip().split(';')[0]
def py(mode):return f'{PY} -I -B {ROOT}/software/863_sweepfinder2_workflow.py '+mode

def prepare():
 if (ROOT/'design/production_submission.json').exists():return
 for d in ['inputs','spectra','scans','neutral','results','figures']:(ROOT/d).mkdir(parents=True,exist_ok=True)
 c=cfg();c.update(status='production_authorized',scan_grid='Fixed1-based positions1001+2000*k;shared exact physical grid after mask;use-lu rather than-lg to ensure same positions across groups and simulations',min_unmasked_bp_50kb=10000,min_retained_snps_50kb=20,min_gridpoints_50kb=5,primary_comparison='Paired eligible50kb windows in both anc/der for each pair',inference_context_bp=550000,scan_windows_per_job=25,nominal_neutral_FPR=[.01,.05],primary_FPR=.01,neutral_unit='OneM0ancestral-target neutral history per independent family;use both population samples,not two correlated M0branches as independent replicates',neutral_calibration='Training-family conditional null thresholds;held-out family false-positive rates reported',uncertainty='Paired1Mb genomic block bootstrap plus paired neutral-training-family threshold bootstrap;2000resamples',null_scope='Conditional on accepted demographic histories,Q100,full-site mutation overlay and observation model;not empirical proof of true neutrality',global_significance=False)
 write(ROOT/'design/config.json',c)
 for name in ['863_sweepfinder2_workflow.py','864_sweepfinder2_empirical_inputs.py','865_sweepfinder2_scan_worker.py','866_sweepfinder2_neutral.py','867_sweepfinder2_collect.py','868_sweepfinder2_position_comparison.py','869_sweepfinder2_spectrum_projection.py']:shutil.copy2(BASE/'scripts'/name,ROOT/'software'/name)
 write(ROOT/'software/source_hashes.json',{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (ROOT/'software').glob('*.py')})
 j=batch('empirical_inputs',f'{PY} -I -B {ROOT}/software/864_sweepfinder2_empirical_inputs.py "$SLURM_ARRAY_TASK_ID"',array='1-14',mem=6,hours=24)
 k=batch('input_audit',py('inputs_ready'),dep=j,mem=4)
 write(ROOT/'design/production_submission.json',dict(extraction=j,input_audit=k,concurrency_limit=None,scavenge=False));print(j,k,flush=True)
def retry(stage,missing,command,after,mem=8):
 if not missing:return False
 p=ROOT/'design'/f'{stage}_recovery.json';a=json.loads(p.read_text())['attempt']+1 if p.exists() else 1
 if a>4:write(ROOT/'results'/f'{stage}_review_needed.json',dict(missing=missing,scope='Technical error review required;not biological failures'));raise RuntimeError(stage+' repeated failures need review')
 j=batch(stage+'_recovery'+str(a),command,array=','.join(map(str,missing)),mem=max(mem,16 if a>1 else mem),hours=168 if a>1 else 24,long=a>1);k=batch(stage+'_reaudit'+str(a),py(after),dep=j,mem=8);write(p,dict(attempt=a,missing=missing,job=j,audit=k));return True
def inputs_ready():
 missing=[i for i in range(1,15) if not (ROOT/'inputs'/f'Chr_{i:02d}'/'completion.json').exists()]
 if retry('inputs',missing,f'{PY} -I -B {ROOT}/software/864_sweepfinder2_empirical_inputs.py "$SLURM_ARRAY_TASK_ID"','inputs_ready',6):return
 if (ROOT/'design/spectrum_submission.json').exists():return
 c=cfg();groups=[g['group_id'] for g in c['groups']];write(ROOT/'design/spectrum_cases.json',[dict(group_id=g) for g in groups]);cases=[]
 # Freeze common paired eligibility and exact test grids before seeing any CLR.
 for pair in ['coast','north','south']:
  anc=next(g for g in groups if g.startswith(pair+'_anc'));der=next(g for g in groups if g.startswith(pair+'_der'))
  for chrom in c['chromosomes']:
   source=ROOT/'inputs'/chrom
   with np.load(source/'windows.npz') as z:
    L=int(z['length']);nw=len(z['callable_bp']);win=np.arange(nw);valid=(win*50000>=250000)&((win+1)*50000+250000<=L)&(z['callable_bp']>=c['min_unmasked_bp_50kb'])&(z['grid_count']>=c['min_gridpoints_50kb'])&(z[anc+'__snps']>=c['min_retained_snps_50kb'])&(z[der+'__snps']>=c['min_retained_snps_50kb']);grid=z['grid'];grid=grid[valid[(grid-1)//50000]]
   # SF2 requires test positions to be spanned by retained markers. Enforce
   # common support using genotype coordinates only,before any CLR is viewed.
   marker={g:np.load(source/f'{g}.markers.npy',mmap_mode='r')['position'] for g in [anc,der]};supported=[]
   for w in np.flatnonzero(valid):
    start=w*50000-250000;end=w*50000+300000;lo=[];hi=[]
    for p in marker.values():
     a=np.searchsorted(p,start+1);b=np.searchsorted(p,end,'right');assert b>a;lo.append(int(p[a]));hi.append(int(p[b-1]))
    test=grid[(grid>w*50000)&(grid<=(w+1)*50000)];test=test[(test>=max(lo))&(test<=min(hi))]
    if len(test)<c['min_gridpoints_50kb']:valid[w]=False
    else:supported.extend(test.tolist())
   grid=np.array(supported,dtype=np.int32)
   write(source/f'{pair}.paired_eligible_windows.json',np.flatnonzero(valid).tolist());(source/f'{pair}.grid.txt').write_text(''.join(str(int(x))+'\n' for x in grid))
   for target,g in [('anc',anc),('der',der)]:
    ww=np.flatnonzero(valid).tolist()
    for offset in range(0,len(ww),c['scan_windows_per_job']):cases.append(dict(case_id=len(cases)+1,pair=pair,target=target,group_id=g,chrom=chrom,windows=ww[offset:offset+c['scan_windows_per_job']],inference_context_bp=550000))
 write(ROOT/'design/scan_cases.json',cases)
 j=batch('background_spectra',py('spectrum "$SLURM_ARRAY_TASK_ID"'),array='1-6',mem=12,hours=24);k=batch('spectrum_audit',py('spectra_ready'),dep=j,mem=8);write(ROOT/'design/spectrum_submission.json',dict(spectra=j,audit=k));print(j,k,flush=True)
def spectrum(index):
 row=json.loads((ROOT/'design/spectrum_cases.json').read_text())[index-1];group=row['group_id'];dest=ROOT/'spectra'/group;dest.mkdir(parents=True,exist_ok=True)
 if (dest/'completion.json').exists():return
 import tempfile
 with tempfile.TemporaryDirectory(prefix='sf2_sfs_',dir=os.environ.get('SLURM_TMPDIR','/tmp')) as tmp:
  combined=Path(tmp)/'genome.sf2'
  with combined.open('wb') as out:
   out.write(b'position\tx\tn\tfolded\n')
   for chrom in cfg()['chromosomes']:
    with gzip.open(ROOT/'inputs'/chrom/f'{group}.sf2.gz','rb') as f:assert f.readline()==b'position\tx\tn\tfolded\n';shutil.copyfileobj(f,out,1024*1024)
  start=time.monotonic()
  with (dest/'spectrum.log').open('w') as log:subprocess.run([str(SF),'-f',str(combined),str(dest/'genome.sfs')],stdout=log,stderr=subprocess.STDOUT,check=True)
  assert (dest/'genome.sfs').stat().st_size>0;write(dest/'completion.json',dict(state='complete',group_id=group,seconds=time.monotonic()-start,whole_genome=True,matched_filtering=True))
def spectra_ready():
 groups=json.loads((ROOT/'design/spectrum_cases.json').read_text());bad=[i for i,r in enumerate(groups,1) if not (ROOT/'spectra'/r['group_id']/'completion.json').exists()]
 if retry('spectra',bad,py('spectrum "$SLURM_ARRAY_TASK_ID"'),'spectra_ready',12):return
 if not (ROOT/'design/scan_submission.json').exists():
  n=len(json.loads((ROOT/'design/scan_cases.json').read_text()));j=batch('chromosome_scans',f'{PY} -I -B {ROOT}/software/865_sweepfinder2_scan_worker.py "$SLURM_ARRAY_TASK_ID"',array=f'1-{n}',mem=4,hours=24);k=batch('scan_audit',py('scans_ready'),dep=j,mem=8);write(ROOT/'design/scan_submission.json',dict(scans=j,audit=k));print(j,k,flush=True)
 neutral_ready()
def scans_ready():
 n=len(json.loads((ROOT/'design/scan_cases.json').read_text()));bad=[i for i in range(1,n+1) if not (ROOT/'scans'/f'case_{i:04d}'/'completion.json').exists()]
 if retry('scans',bad,f'{PY} -I -B {ROOT}/software/865_sweepfinder2_scan_worker.py "$SLURM_ARRAY_TASK_ID"','scans_ready',6):return
 write(ROOT/'results/empirical_scan_complete.json',dict(state='complete',cases=n));maybe_collect()
def neutral_ready():
 if (ROOT/'design/neutral_submission.json').exists():return
 m=module('neutral_design',ROOT/'software/866_sweepfinder2_neutral.py');ready=m.prepare()
 if not ready:
  j=batch('neutral_reference_wait',py('neutral_ready'),mem=2,hours=1,begin='now+30minutes');write(ROOT/'design/neutral_reference_wait.json',dict(next_check_job=j,reason='Waiting for prespecified neutral M0 inputs;not excluding slow families or running new forward simulations'));return
 n=len(json.loads((ROOT/'design/neutral_cases.json').read_text()));j=batch('neutral_calibration',f'{PY} -I -B {ROOT}/software/866_sweepfinder2_neutral.py run "$SLURM_ARRAY_TASK_ID"',array=f'1-{n}',mem=6,hours=24);k=batch('neutral_audit',py('neutral_done'),dep=j,mem=8);write(ROOT/'design/neutral_submission.json',dict(cases=n,jobs=j,audit=k));print(j,k,flush=True)
def module(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def neutral_done():
 n=len(json.loads((ROOT/'design/neutral_cases.json').read_text()));bad=[i for i in range(1,n+1) if not (ROOT/'neutral'/f'case_{i:04d}'/'completion.json').exists()]
 if retry('neutral',bad,f'{PY} -I -B {ROOT}/software/866_sweepfinder2_neutral.py run "$SLURM_ARRAY_TASK_ID"','neutral_done',6):return
 write(ROOT/'results/neutral_calibration_complete.json',dict(state='complete',cases=n));maybe_collect()
def maybe_collect():
 with (ROOT/'design/collect.lock').open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX)
  if not all((ROOT/'results'/f'{s}_complete.json').exists() for s in ['empirical_scan','neutral_calibration']):return
  if (ROOT/'results/completion.json').exists():return
  subprocess.run([str(BASE/'tools/discoal_report_env/bin/python'),'-I','-B',str(ROOT/'software/867_sweepfinder2_collect.py')],check=True)
if __name__=='__main__':
 fn=globals()[sys.argv[1]];fn(int(sys.argv[2])) if len(sys.argv)>2 else fn()
