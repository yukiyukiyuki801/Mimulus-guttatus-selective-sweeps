from common import *
import numpy as np,collections,itertools,math,time
from scipy.stats import hypergeom
from cyvcf2 import VCF

def extract(task):
 d=task['source'];chrom=task['chrom'];src=read(R/'design/sources.json')[d];out=R/f'inputs/{d}/{chrom}';out.mkdir(parents=True,exist_ok=True)
 if (out/'completion.json').exists():return
 tmp=out/'source.bcf';seen=collections.Counter();begin=time.time()
 if not tmp.exists():
  q=out/'source.partial.bcf'
  run([BCF,'view','-r',chrom,'-T',task['bed'],'-S',R/f'design/{d}.samples.txt','-Ob','-o',q,src['path']]);q.replace(tmp)
 v=VCF(str(tmp));assert v.samples==src['selected'];v.close()
 median=None
 if d=='lab':
  v=VCF(str(tmp));dd=[float(r.INFO.get('DP',0))/src['original_n_samples'] for r in v];v.close();median=float(np.median(dd)) if dd else 0
 v=VCF(str(tmp));bi=0;pp=[];gg=[];refs=[];alts=[];filt=collections.Counter()
 def flush():
  nonlocal bi
  dest=out/f'block_{bi:03d}.npz'
  if not dest.exists():
   q=dest.with_suffix('.partial.npz');np.savez_compressed(q,pos=np.array(pp,dtype=np.int32),dosage=np.array(gg,dtype=np.int8).reshape(-1,len(v.samples)),ref=np.array(refs,dtype='S1'),alt=np.array(alts,dtype='S1'));q.replace(dest)
  write(out/f'block_{bi:03d}.json',dict(start=bi*1000000,records=len(pp),filters=dict(filt)))
 for position,rs in itertools.groupby(v,key=lambda r:r.POS):
  rs=list(rs);p=position-1
  while p>=(bi+1)*1000000:flush();bi+=1;pp.clear();gg.clear();refs.clear();alts.clear();filt.clear()
  filt['source_coordinates']+=1
  variants=[r for r in rs if r.ALT];chosen=variants or rs
  keys={(r.REF,tuple(r.ALT)) for r in chosen}
  if len(keys)!=1:filt['conflicting_duplicate']+=1;continue
  r=chosen[0]
  if len(r.REF)!=1 or r.REF not in 'ACGT' or len(r.ALT)>1 or any(len(a)!=1 or a not in 'ACGT' for a in r.ALT):filt['non_simple_biallelic']+=1;continue
  md=float(r.INFO.get('DP',0))/src['original_n_samples']
  if d=='hutchinson':
   if not 5<=md<=20:filt['source_mean_depth']+=1;continue
   if r.ALT and (r.QUAL is None or r.QUAL<30):filt['SNPQUAL']+=1;continue
  elif not .5*median<=md<=2*median:filt['source_relative_depth']+=1;continue
  def dosage(r):
   g=np.array(r.genotypes,dtype=np.int16)[:,:2];dp=r.format('DP')
   assert dp is not None,'Source lacks perGTdepth'
   ok=(g>=0).all(1)&(g<=1).all(1)&(dp[:,0]>=3);a=g.sum(1).astype(np.int8);a[~ok]=-1;return a
  g=dosage(r)
  if any(not np.array_equal(g,dosage(other)) for other in chosen[1:]):filt['conflicting_duplicate_genotypes']+=1;continue
  pp.append(p);gg.append(g);refs.append(r.REF);alts.append(r.ALT[0] if r.ALT else '.');filt['retained']+=1
  if len(pp)%10000==0:write(out/'progress.json',dict(position=position,block=bi,retained_current_block=len(pp),seconds=time.time()-begin))
 while bi*1000000<task['length']:flush();bi+=1;pp.clear();gg.clear();refs.clear();alts.clear();filt.clear()
 v.close();write(out/'completion.json',dict(state='complete',source=d,chrom=chrom,blocks=bi,lab_chrom_fourfold_depth_median=median,source_n_samples=src['original_n_samples'],selected_samples=len(src['selected']),seconds=time.time()-begin));tmp.unlink()

def observed_block(task):
 chrom=task['chrom'];bi=task['block'];datasets=read(R/'design/datasets.json');sources=read(R/'design/sources.json');cache={}
 for d in sources:
  p=R/f'inputs/{d}/{chrom}/block_{bi:03d}.npz'
  with np.load(p) as z:cache[d]={k:z[k] for k in z.files}
 orders={d:{s:i for i,s in enumerate(cfg['selected'])} for d,cfg in sources.items()};hist={};audit=[]
 for ds in datasets:
  involved=sorted({s['source'] for s in ds['samples']});indices={d:[orders[d][s['sample']] for s in ds['samples'] if s['source']==d] for d in involved}
  x=cache[involved[0]];pos=x['pos'];align={involved[0]:np.arange(len(pos))};compat=np.ones(len(pos),bool)
  if len(involved)==2:
   y=cache[involved[1]];pos,ia,ib=np.intersect1d(x['pos'],y['pos'],assume_unique=True,return_indices=True);align={involved[0]:ia,involved[1]:ib}
   ar=x['alt'][ia];br=y['alt'][ib];compat=(x['ref'][ia]==y['ref'][ib])&((ar==b'.')|(br==b'.')|(ar==br))
  called=np.zeros(len(pos),dtype=np.int32);ac=np.zeros_like(called)
  for d in involved:
   sub=cache[d]['dosage'][align[d]][:,indices[d]];called+=(sub>=0).sum(1);ac+=np.maximum(sub,0).sum(1)
  ok=compat&(called>=math.ceil(.8*ds['n_individuals']));an=2*called[ok];ac=ac[ok];nv=int(((ac>0)&(ac<an)).sum());L=len(ac)
  values,count=np.unique(an.astype(np.int64)*(2*ds['n_individuals']+1)+ac,return_counts=True)
  hist[ds['id']+'_hist']=np.c_[values//(2*ds['n_individuals']+1),values%(2*ds['n_individuals']+1),count].astype(np.int64)
  audit.append(dict(dataset=ds['id'],chrom=chrom,block=bi,intersection_sites=len(pos),allele_compatible=int(compat.sum()),callable_sites=L,variable_sites=nv,invariant_sites=L-nv))
 dest=R/f'inputs/hist/{chrom}_{bi:03d}.npz';dest.parent.mkdir(exist_ok=True);q=dest.with_suffix('.partial.npz');np.savez_compressed(q,**hist);q.replace(dest);write(dest.with_suffix('.json'),audit)

def spectrum(hist,q):
 h=hist[hist[:,0]>=q];fold=np.zeros(q//2+1);unfold=np.zeros(q+1)
 if not len(h):return fold
 # Fold symmetry permits counting minor copies before evaluating the same exact hypergeometric expectation.
 maxan=int(h[:,0].max())+1;key=h[:,0]*maxan+np.minimum(h[:,1],h[:,0]-h[:,1]);keys,rev=np.unique(key,return_inverse=True)
 counts=np.bincount(rev,weights=h[:,2]);an=keys//maxan;ac=keys%maxan
 for a in range(0,len(keys),2048):
  p=hypergeom.pmf(np.arange(q+1)[None,:],an[a:a+2048,None],ac[a:a+2048,None],q);p/=p.sum(1)[:,None];unfold+=(p*counts[a:a+2048,None]).sum(0)
 np.add.at(fold,np.minimum(np.arange(q+1),q-np.arange(q+1)),unfold)
 assert np.isfinite(fold).all() and np.isclose(fold.sum(),h[:,2].sum(),rtol=1e-10,atol=1e-5)
 return fold

def assemble():
 datasets=read(R/'design/datasets.json');tasks=read(R/'design/block_tasks.json');report=[];fitsets=[];allqa=[]
 for ds in datasets:
  counts=collections.Counter();qa=[]
  for task in tasks:
   p=R/f'inputs/hist/{task["chrom"]}_{task["block"]:03d}.npz'
   with np.load(p) as z:
    for an,ac,n in z[ds['id']+'_hist']:counts[int(an),int(ac)]+=int(n)
   a=next(a for a in read(p.with_suffix('.json')) if a['dataset']==ds['id']);qa.append(a)
  h=np.array([[a,b,n] for (a,b),n in sorted(counts.items())],dtype=np.int64)
  L=int(h[:,2].sum()) if len(h) else 0
  if not L:report.append(dict(dataset=ds['id'],state='held_no_callable_sites'));continue
  n=2*ds['n_individuals'];candidates=sorted({q for q in [*range(4,22,2),30,40,60,80,min(80,n)//2*2] if 4<=q<=min(80,n)})
  curves=[dict(dataset=ds['id'],nseq=q,callable_sites=int(h[h[:,0]>=q,2].sum()),segregating_mass=float(spectrum(h,q)[1:].sum())) for q in candidates];base=curves[0]['callable_sites'];eligible=[x for x in curves if x['callable_sites']>=.8*base and x['segregating_mass']>=1000]
  if not eligible:report.append(dict(dataset=ds['id'],state='held_insufficient_SFS_information',callable_sites=L));continue
  q=max(x['nseq'] for x in eligible);s=spectrum(h,q)
  choices=[(ds['id'],q,1,'primary_projection')]
  if ds['role']=='primary':
   choices.append((ds['id']+'_no_singletons',q,2,'exclude_singletons'))
   lower=[x for x in eligible if x['nseq']<q]
   if lower:choices.append((ds['id']+'_lower_projection',max(x['nseq'] for x in lower),1,'lower_projection'))
  for name,qn,minbin,sensitivity in choices:
   sf=spectrum(h,qn);length=int(round(sf.sum()));out=R/f'inputs/sfs/{name}';out.mkdir(parents=True,exist_ok=True);np.savez_compressed(out/'sfs.npz',folded=sf,nseq=qn,L=length,hist=h)
   assert len(sf)==qn//2+1 and sf[0]>0 and np.isfinite(sf).all();assert length<=L
   fitsets.append(dict(id=name,dataset=ds['id'],parent=ds['parent'],kind=ds['kind'],role=ds['role'],sensitivity=sensitivity,n_individuals=ds['n_individuals'],nseq=qn,L=length,S=float(sf[1:].sum()),minbin=minbin,seed=seed('stairway:'+name)))
  report.append(dict(dataset=ds['id'],state='ready',n_individuals=ds['n_individuals'],nseq=q,callable_sites=int(s.sum()),variable_observed=int(h[(h[:,1]>0)&(h[:,1]<h[:,0]),2].sum()),invariant_observed=int(h[(h[:,1]==0)|(h[:,1]==h[:,0]),2].sum()),projected_variable_mass=float(s[1:].sum()),projection=curves));allqa+=qa
 tsv(R/'results/block_variant_invariant_audit.tsv',allqa);write(R/'results/input_audit.json',report);tsv(R/'results/input_summary.tsv',[{k:v for k,v in r.items() if k!='projection'} for r in report]);write(R/'design/fitsets.json',fitsets);write(R/'inputs/completion.json',dict(state='complete',datasets=len(datasets),fitsets=len(fitsets),held=[x for x in report if x['state']!='ready'],absent_sites_never_invented=True))
