#!/usr/bin/env python3
"""One streaming VCF read per chromosome, six matched SF2 inputs and QC panels."""
from pathlib import Path
import os,sys,json,csv,gzip,time,math
from collections import Counter
import numpy as np
from cyvcf2 import VCF
BASE=Path(os.environ.get('CH4_BASE',Path.cwd())).resolve();ROOT=BASE/'selection_scans/sweepfinder2_six_groups_20261026'
def write(p,v):
 p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_name(p.name+'.tmp');tmp.write_text(json.dumps(v,indent=2)+'\n');tmp.replace(p)
def mask_for(chrom,length):
 mask=np.ones(length,bool)
 with gzip.open(BASE/f'smcpp_runs/smcpp_six_focal_variant_mask/mask/by_chr/six_focal.{chrom}.snpable_plus_failed_variants.mask.bed.gz','rt') as f:
  for line in f:
   c,a,b=line.split()[:3]
   if c==chrom:mask[int(a):int(b)]=False
 return mask

def run(index):
 start=time.monotonic();cfg=json.loads((ROOT/'design/config.json').read_text());chrom=f'Chr_{index:02d}';out=ROOT/'inputs'/chrom;out.mkdir(parents=True,exist_ok=True)
 if (out/'completion.json').exists():return
 v=VCF(str(BASE/cfg['source_vcfs'].format(chrom=chrom)));length=dict(zip(v.seqnames,v.seqlens))[chrom];mask=mask_for(chrom,length);nw=(length+49999)//50000;sampleindex={s:i for i,s in enumerate(v.samples)};groups=[r['group_id'] for r in cfg['groups']];meta={r['group_id']:r for r in cfg['groups']};indices={g:np.array([sampleindex[s] for s in (BASE/f'selection_scans/six_focal_groups/samples/{g}.samples.txt').read_text().split()]) for g in groups};handles={g:gzip.open(out/f'{g}.sf2.gz.tmp','wt',compresslevel=3) for g in groups}
 for f in handles.values():f.write('position\tx\tn\tfolded\n')
 counts={g:np.zeros(nw,np.int64) for g in groups};patterns={g:[] for g in groups};markers={g:[] for g in groups};stats=Counter();pos=[];gen=[]
 def flush():
  if not pos:return
  pp=np.asarray(pos,np.int32);gg=np.asarray(gen,np.int8);win=(pp-1)//50000
  for name in groups:
   h=gg[:,indices[name],:];valid=(h>=0).all(2)&(h<=1).all(2);n=valid.sum(1)*2;alt=np.where(valid[:,:,None],h,0).sum((1,2));keep=(n>=2*meta[name]['minimum_complete_diploids'])&(alt>0)&(alt<n);x=np.minimum(alt,n-alt);ii=np.flatnonzero(keep)
   if len(ii):
    handles[name].write(''.join(f'{pp[j]}\t{x[j]}\t{n[j]}\t1\n' for j in ii));counts[name]+=np.bincount(win[ii],minlength=nw)
    mk=np.empty(len(ii),dtype=[('position','<i4'),('x','u1'),('n','u1')]);mk['position']=pp[ii];mk['x']=x[ii];mk['n']=n[ii];markers[name].append(mk)
   # Patterns precede own-group call/segregation filtering,as required for observation matching.
   missing=np.sum((~valid).astype(np.uint64)*(np.uint64(1)<<np.arange(len(indices[name]),dtype=np.uint64)),axis=1,dtype=np.uint64);patterns[name].append((win.astype(np.uint64)<<np.uint64(32))|missing)
  pos.clear();gen.clear()
 previous=None;duplicate=False
 def consume(rec):
  if rec is None:return
  p,ref,alt,g=rec
  if not mask[p-1]:stats['excluded_by_shared_mask']+=1;return
  pos.append(p);gen.append(g);stats['valid_source_records']+=1
  if len(pos)>=4096:flush()
 for rec in v(chrom):
  stats['source_records']+=1
  if previous is not None and rec.POS==previous[0]:duplicate=True;stats['duplicate_records']+=1;continue
  if previous is not None and not duplicate:consume(previous)
  previous=None;duplicate=False
  if len(rec.REF)!=1 or len(rec.ALT)!=1 or len(rec.ALT[0])!=1 or rec.REF not in 'ACGT' or rec.ALT[0] not in 'ACGT':stats['non_biallelic_ACGT']+=1;continue
  previous=(rec.POS,rec.REF,rec.ALT[0],np.asarray(rec.genotypes,np.int16)[:,:2].astype(np.int8))
 if previous is not None and not duplicate:consume(previous)
 flush();v.close()
 for name in groups:
  handles[name].close();(out/f'{name}.sf2.gz.tmp').replace(out/f'{name}.sf2.gz');np.save(out/f'{name}.markers.npy',np.concatenate(markers[name]));markers[name].clear();a=np.concatenate(patterns[name]) if patterns[name] else np.array([],np.uint64);key,n=np.unique(a,return_counts=True);np.savez_compressed(out/f'{name}.missing_patterns.npz',window=(key>>np.uint64(32)).astype(np.int32),missing_bits=(key&np.uint64(0xffffffff)).astype(np.uint32),counts=n.astype(np.int32));patterns[name].clear()
 call=np.array([mask[a:min(length,a+50000)].sum() for a in range(0,length,50000)],np.int64);grid=np.arange(1001,length+1,2000,dtype=np.int32);grid=grid[mask[grid-1]];gw=(grid-1)//50000;gcount=np.bincount(gw,minlength=nw)
 np.savez_compressed(out/'windows.npz',callable_mask_packed=np.packbits(mask),length=length,callable_bp=call,grid=grid,grid_count=gcount,**{g+'__snps':counts[g] for g in groups})
 rows=[]
 for k in range(nw):
  a=k*50000;b=min(length,a+50000)
  r=dict(chrom=chrom,start0=a,end0=b,full_50kb=(b-a==50000),unmasked_bp=int(call[k]),grid_points=int(gcount[k]))
  for group in groups:r[group+'__snps']=int(counts[group][k])
  rows.append(r)
 with (out/'window_qc.tsv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
 write(out/'completion.json',dict(state='complete',chrom=chrom,length=length,seconds=time.monotonic()-start,source_stats=dict(stats),group_retained_snps={g:int(counts[g].sum()) for g in groups},group_names=groups,missing_patterns_before_target_filters=True,uniform_fixed_physical_grid=True));print(chrom,'complete',round(time.monotonic()-start),flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
