#!/usr/bin/env python3
"""Fixed550kb inference contexts,central50kb score grid,global group spectrum.
Chunking is computational only;all physical positions/context rules are frozen.
"""
from pathlib import Path
import os,sys,json,csv,subprocess,tempfile,time,importlib.util
import numpy as np
BASE=Path(os.environ.get('CH4_BASE',Path.cwd())).resolve();ROOT=BASE/'selection_scans/sweepfinder2_six_groups_20261026';SF=BASE/'tools/SweepFinder2/SweepFinder2'
sp=importlib.util.spec_from_file_location('spectrum_projection',ROOT/'software/869_sweepfinder2_spectrum_projection.py');projection=importlib.util.module_from_spec(sp);sp.loader.exec_module(projection)
def write(p,v):tmp=p.with_name(p.name+'.tmp');tmp.write_text(json.dumps(v,indent=2)+'\n');tmp.replace(p)
def run(index):
 row=json.loads((ROOT/'design/scan_cases.json').read_text())[index-1];out=ROOT/'scans'/f'case_{index:04d}';out.mkdir(parents=True,exist_ok=True)
 if (out/'completion.json').exists():return
 source=ROOT/'inputs'/row['chrom'];markers=np.load(source/f"{row['group_id']}.markers.npy",mmap_mode='r');pos=markers['position'];grid=np.loadtxt(source/(row['pair']+'.grid.txt'),dtype=int,ndmin=1);done={}
 if (out/'window_scores.jsonl').exists():
  for line in (out/'window_scores.jsonl').read_text().splitlines():
   try:r=json.loads(line);done[r['window_index']]=r
   except json.JSONDecodeError:pass
 # Rewrite only intact records,so a truncated final record cannot corrupt a retry.
 with (out/'window_scores.jsonl').open('w') as f:
  for r in done.values():f.write(json.dumps(r)+'\n')
 started=time.monotonic()
 with tempfile.TemporaryDirectory(prefix=f'sf2_context_{index}_',dir=os.environ.get('SLURM_TMPDIR','/tmp')) as tmp:
  tmp=Path(tmp)
  for window in row['windows']:
   if window in done:continue
   center=window*50000;start=center-250000;end=center+300000;lo=np.searchsorted(pos,start+1);hi=np.searchsorted(pos,end,'right');a=markers[lo:hi];test=grid[(grid>center)&(grid<=center+50000)];assert len(test)>=5 and len(a)>20
   local=a['position']-start;assert local[0]<=test.min()-start and local[-1]>=test.max()-start
   with (tmp/'context.sf2').open('w') as f:
    f.write('position\tx\tn\tfolded\n')
    f.writelines(f'{int(p)}\t{int(x)}\t{int(n)}\t1\n' for p,x,n in zip(local,a['x'],a['n']))
   (tmp/'grid.txt').write_text(''.join(str(int(p-start))+'\n' for p in test));cmd=[str(SF),'-lu',str(tmp/'grid.txt'),str(tmp/'context.sf2'),str(projection.spectrum_for(row['group_id'],int(a['n'].max()))),str(tmp/'scan.tsv')]
   write(out/'status.json',dict(state='scanning',case=row,current_window=window,complete_windows=len(done)))
   with (out/'scan.log').open('a') as log:
    log.write(f'window={window}\n');log.flush();subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
   rr=list(csv.DictReader((tmp/'scan.tsv').open(),delimiter='\t'));assert len(rr)==len(test)
   assert all(np.isfinite(float(r['LR'])) and np.isfinite(float(r['alpha'])) for r in rr)
   best=max(rr,key=lambda r:float(r['LR']));result=dict(pair=row['pair'],target=row['target'],group_id=row['group_id'],chrom=row['chrom'],window_index=window,start0=center,end0=center+50000,max_CLR=float(best['LR']),peak_position1=int(round(float(best['location'])))+start,alpha_at_peak=float(best['alpha']),grid_points=len(test),context_start0=start,context_end0=end,context_snps=len(a),central_snps=int(np.sum((a['position']>center)&(a['position']<=center+50000))))
   with (out/'grid_scores.tsv').open('a') as f:
    if f.tell()==0:f.write('window_index\tposition1\tCLR\talpha\n')
    for r in rr:f.write(f"{window}\t{int(round(float(r['location'])))+start}\t{r['LR']}\t{r['alpha']}\n")
   with (out/'window_scores.jsonl').open('a') as f:f.write(json.dumps(result)+'\n')
   done[window]=result
 assert set(row['windows'])<=set(done);write(out/'completion.json',dict(state='complete',case=row,windows=len(row['windows']),seconds_this_attempt=time.monotonic()-started,context_bp=550000,paired_grid_and_global_spectrum=True));print(row['group_id'],row['chrom'],len(row['windows']),'windows complete',flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
