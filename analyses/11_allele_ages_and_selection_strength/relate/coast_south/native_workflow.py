"""North-matched native preparation/marker methods; sample sizes and pool prefix adapted."""
from pathlib import Path
import collections,csv,fcntl,gzip,hashlib,importlib.util,json,math,os,re,shlex,shutil,subprocess,sys,time,traceback
import numpy as np
B=Path(__file__).resolve().parents[3]
ROOT=None
PY=B/'tools/slim_candidate_env/bin/python'
RELATE=B/'tools/relate/relate_v1.2.4_x86_64_static'

def read(p):return json.loads(Path(p).read_text())

def write(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+f'.{os.getpid()}.tmp')
 t.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n');t.replace(p)

def append(p,x):
 with p.open('a') as f:f.write(json.dumps(x,allow_nan=False)+'\n')

def table(p,rows):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 keys=list(dict.fromkeys(k for r in rows for k in r))
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=keys,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)

def tsv(p):return list(csv.DictReader(Path(p).open(),delimiter='\t'))

def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for x in iter(lambda:f.read(4*1024*1024),b''):h.update(x)
 return h.hexdigest()

def module(name,p):
 s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m

def cfg():return read(ROOT/'design/contract.json')

def row(i):return read(ROOT/'design/windows.json')[i-1]

def chrom(i):return read(ROOT/'design/chromosomes.json')[i-1]

def run(args,cwd,log):
 with Path(log).open('a') as f:
  f.write(json.dumps(list(map(str,args)))+'\n');f.flush()
  subprocess.run(list(map(str,args)),cwd=cwd,stdout=f,stderr=subprocess.STDOUT,check=True)

def input_chrom(i):
 from cyvcf2 import VCF
 q=chrom(i);c=cfg();name=q['chrom'];L=int(q['chrom_len']);out=ROOT/'inputs'/name;out.mkdir(exist_ok=True)
 if (out/'completion.json').exists():return
 start=time.time();names=c['groups']['anc']+c['groups']['der'];na=len(c['groups']['anc']);mask=np.ones(L,bool)
 bed=B/f'smcpp_runs/smcpp_six_focal_variant_mask/mask/by_chr/six_focal.{name}.snpable_plus_failed_variants.mask.bed.gz'
 with gzip.open(bed,'rt') as f:
  for line in f:
   cc,a,b=line.split()[:3]
   if cc==name:mask[max(0,int(a)):min(L,int(b))]=False
 v=VCF(q['vcf'],samples=names);ix=[v.samples.index(x) for x in names];pp=[];gg=[];refs=[];alts=[];seen=set();dups=set();counts=collections.Counter()
 for z in v(name):
  p=z.POS-1;counts['source_records']+=1
  if p in seen:dups.add(p)
  seen.add(p)
  if not mask[p]:continue
  if len(z.REF)!=1 or len(z.ALT)!=1 or len(z.ALT[0])!=1 or z.REF not in 'ACGT' or z.ALT[0] not in 'ACGT':mask[p]=False;counts['non_simple_masked']+=1;continue
  g=np.asarray(z.genotypes,np.int16)[ix,:2].astype(np.int8);valid=((g>=0)&(g<=1)).all(1);g[~valid]=-1
  if valid[:na].mean()<.5 or valid[na:].mean()<.5:mask[p]=False;counts['low_called_masked']+=1;continue
  n=2*valid.sum();k=np.where(valid[:,None],g,0).sum()
  if k==0 or k==n:counts['pair_monomorphic']+=1;continue
  pp.append(p);gg.append(g);refs.append(z.REF);alts.append(z.ALT[0])
 v.close();pp=np.asarray(pp,np.int32);g=np.asarray(gg,np.int8);refs=np.asarray(refs,'U1');alts=np.asarray(alts,'U1');mask[list(dups)]=False
 keep=mask[pp];pp,g,refs,alts=pp[keep],g[keep],refs[keep],alts[keep]
 # Store one byte per base; homozygous REF calls also polarize SNPs whose ALT
 # representation differs between the all-sites and focal VCFs.
 ancestry=np.zeros(L,np.uint8);porch=B/f'genetic_load_six_focal/sift4g_six_focal_uniref100/outgroup/Porch.{name}.allSites.vcf.gz';pv=VCF(str(porch));assert len(pv.samples)==1
 for z in pv(name):
  h=z.genotypes[0];a=int(h[0]);bases=[z.REF]+z.ALT
  if a>=0 and int(h[1])==a and a<len(bases) and bases[a] in ['A','C','G','T']:ancestry[z.POS-1]=ord(bases[a])
 pv.close();a=ancestry[pp];rf=np.array([ord(x) for x in refs],np.uint8);al=np.array([ord(x) for x in alts],np.uint8);known=(a==rf)|(a==al);mask[pp[~known]]=False;counts['unknown_polarity_masked']=int((~known).sum());pp,g,refs,alts,a=pp[known],g[known],refs[known],alts[known],a[known];flip=a==np.array([ord(x) for x in alts],np.uint8)
 np.savez_compressed(out/'original.npz',positions=pp,genotypes=g,REF=refs,ALT=alts,flip=flip,callable_packed=np.packbits(mask))
 inp=out/'pool.vcf'
 with inp.open('w') as f:
  f.write(f'##fileformat=VCFv4.2\n##contig=<ID=1,length={L}>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(names)+'\n')
  codes=np.array(['0/0','0/1','1/1','./.']);valid=(g>=0).all(2);dos=np.where(valid,g.sum(2),3)
  for p,r,a,x in zip(pp,refs,alts,dos):f.write(f'1\t{p+1}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t'+'\t'.join(codes[x])+'\n')
 (out/'beagle.map').write_text(f'1 . 0 1\n1 . {(L-1)*c["recombination_rate"]*100:.12g} {L}\n')
 run(['java','-Xmx'+str(max(2,int(float(os.environ.get('RELATE_MEMORY_GB','16'))*.55)))+'g','-jar',B/'argscape_test_chr1/tools/beagle.29Oct24.c8e.jar','gt='+str(inp),'out='+str(out/'phase'),'map='+str(out/'beagle.map'),'nthreads='+os.environ.get('SLURM_CPUS_PER_TASK','4'),'impute=true','seed='+str(c['seed']+i)],out,out/'phase.log')
 phase=VCF(str(out/'phase.vcf.gz'));order=[phase.samples.index(x) for x in names];hh=[];pos=[]
 for z in phase:
  x=np.asarray(z.genotypes,np.int16)[order];assert x[:,2].all() and ((x[:,:2]>=0)&(x[:,:2]<=1)).all();hh.append(x[:,:2].reshape(-1));pos.append(z.POS-1)
 phase.close();hh=np.asarray(hh,np.int8);assert np.array_equal(pos,pp);assert np.array_equal(hh.reshape(g.shape).sum(2)[valid],g.sum(2)[valid]),'Beaglechangedcalledgenotypes'
 nA=2*valid[:,:na].sum(1);nD=2*valid[:,na:].sum(1)
 hh[flip]=1-hh[flip];fA=np.where(g[:,:na,:]>=0,g[:,:na,:],0).sum((1,2))/nA;fD=np.where(g[:,na:,:]>=0,g[:,na:,:],0).sum((1,2))/nD;fA[flip]=1-fA[flip];fD[flip]=1-fD[flip]
 keep=(hh.sum(1)>0)&(hh.sum(1)<hh.shape[1]);mask[pp[~keep]]=False;pp,hh,refs,alts,flip,fA,fD,nA,nD=pp[keep],hh[keep],refs[keep],alts[keep],flip[keep],fA[keep],fD[keep],nA[keep],nD[keep];assert len(pp)>1000 and np.all(np.diff(pp)>0)
 cs=np.r_[np.uint32(0),np.cumsum(mask,dtype=np.uint32)];dist=np.diff(cs[np.r_[pp,L]]);assert (dist>0).all();haps=out/'pool.haps'
 with haps.open('w') as f:
  for p,x,r,a,fl in zip(pp,hh,refs,alts,flip):f.write(f'{i} {name}_{p+1} {p+1} {a if fl else r} {r if fl else a} '+' '.join(map(str,x))+'\n')
 (out/'pool.sample').write_text('ID_1 ID_2 missing\n0 0 0\n'+''.join(f'{n} {n} 0\n' for n in names))
 (out/'pool.dist').write_text('#pos dist\n'+''.join(f'{p+1} {d}\n' for p,d in zip(pp,dist)))
 (out/'pool.map').write_text(f'pos COMBINED_rate Genetic_Map\n1 {c["recombination_rate"]*1e8} 0\n{L} {c["recombination_rate"]*1e8} {(L-1)*c["recombination_rate"]*100}\n')
 for block in np.unique(pp//1000000):
  k=pp//1000000==block;np.savez_compressed(out/f'block_{block:03d}.npz',positions=pp[k],haplotypes=hh[k],REF=refs[k],ALT=alts[k],flip=flip[k],freq_anc=fA[k],freq_der=fD[k],called_anc=nA[k],called_der=nD[k])
 write(out/'completion.json',dict(state='complete',chrom=name,SNPs=len(pp),callable_bp=int(mask.sum()),called_genotype_changes=0,names=names,pooled_haplotypes=2*len(names),duplicates_excluded=len(dups),counts=dict(counts),vcf_source=q['vcf'],source_SHA256=digest(q['vcf']),porch_SHA256=digest(porch),mask_SHA256=digest(bed),seconds=time.time()-start,ancestral_proxy_uncertainty=True))
 # These are newly made, reproducible intermediates; raw genotype NPZ and haps
 # retain the input/audit. Preserve all old project outputs.
 for p in [inp,out/'phase.vcf.gz',out/'phase.vcf.gz.tbi',out/'phase.vcf.gz.csi']:
  if p.exists():p.unlink()

def initial(i):
 q=chrom(i);c=cfg();inp=ROOT/'inputs'/q['chrom'];out=ROOT/'initial';done=out/f'complete_{i}.json'
 if done.exists():return
 run([RELATE/'bin/Relate','--mode','All','--haps',inp/'pool.haps','--sample',inp/'pool.sample','--map',inp/'pool.map','--dist',inp/'pool.dist','-m',str(c['mu']),'-N',str(c['initial_haploid_N']),'-o',f'raw_chr{i}','--memory',str(max(1,int(float(os.environ.get('RELATE_MEMORY_GB','16'))*.5))),'--seed',str(c['seed']+100+i)],out,out/f'chr{i}.log')
 assert (out/f'raw_chr{i}.anc').stat().st_size>0 and (out/f'raw_chr{i}.mut').stat().st_size>0
 write(done,dict(state='complete',chrom=q['chrom'],haploid_N=c['initial_haploid_N']))

def ancestral_mask(i):
 """Match polarized-SNP ascertainment and mutation opportunity at ALL bases.

 Existing phasing and allele states do not change. This separate idempotent
 stage also repairs the initial input constructor's SNP-only polarity mask.
 """
 from cyvcf2 import VCF
 q=chrom(i);out=ROOT/'inputs'/q['chrom'];L=int(q['chrom_len'])
 if (out/'ancestral_mask_completion.json').exists():return
 with np.load(out/'original.npz') as z:original={k:z[k] for k in z.files}
 mask=np.unpackbits(original['callable_packed'])[:L].astype(bool);before=int(mask.sum());known=np.zeros(L,bool)
 v=VCF(str(B/f'genetic_load_six_focal/sift4g_six_focal_uniref100/outgroup/Porch.{q["chrom"]}.allSites.vcf.gz'))
 for s in v(q['chrom']):
  h=s.genotypes[0];a=int(h[0]);bases=[s.REF]+s.ALT
  if a>=0 and int(h[1])==a and a<len(bases) and bases[a] in ['A','C','G','T']:known[s.POS-1]=True
 v.close();mask &= known;assert mask[original['positions']].all(),'PolarizedSNPmusthaveancestralavailability'
 archive=ROOT/'design/ancestral_callability_correction_20261107';archive.mkdir(exist_ok=True)
 np.savez_compressed(archive/f'{q["chrom"]}_previous_mask.npz',callable_packed=original['callable_packed'])
 original['callable_packed']=np.packbits(mask);tmp=out/'original.mask_update.npz';np.savez_compressed(tmp,**original);tmp.replace(out/'original.npz')
 p=original['positions'];cs=np.r_[np.uint32(0),np.cumsum(mask,dtype=np.uint32)];dist=np.diff(cs[np.r_[p,L]]);assert (dist>0).all()
 (out/'pool.dist').write_text('#pos dist\n'+''.join(f'{j+1} {d}\n' for j,d in zip(p,dist)))
 complete=read(out/'completion.json');complete.update(callable_bp=int(mask.sum()),callable_bp_before_ancestral_availability=before,ancestral_availability_applied_to_all_bases=True);write(out/'completion.json',complete)
 write(out/'ancestral_mask_completion.json',dict(state='complete',chrom=q['chrom'],before_callable_bp=before,after_callable_bp=int(mask.sum()),polarized_SNPs=len(p),all_polarized_SNPs_retained=True,phasing_and_called_genotypes_unchanged=True,dist_SHA256=digest(out/'pool.dist')))

def coalescence():
 c=cfg();out=ROOT/'coalescence'
 if (out/'completion.json').exists():return
 names=c['groups']['anc']+c['groups']['der'];(out/'pooled.poplabels').write_text('sample population group sex\n'+''.join(f'{n} Pool Pool NA\n' for n in names))
 run(['bash',RELATE/'scripts/EstimatePopulationSize/EstimatePopulationSize.sh','-i',ROOT/'initial/raw','-o','pool','--first_chr','1','--last_chr','14','--poplabels','pooled.poplabels','-m',str(c['mu']),'--years_per_gen','1','--bins',c['coalescence_bins'],'--num_iter',str(c['coalescence_iterations']),'--threads',os.environ.get('SLURM_CPUS_PER_TASK','32'),'--seed',str(c['seed']+200),'--noplot'],out,out/'estimate.log')
 assert (out/'pool.coal').exists()
 for i in range(1,15):assert (out/f'pool_chr{i}.anc').exists() or (out/f'pool_chr{i}.anc.gz').exists()
 write(out/'completion.json',dict(state='complete',method='AuthorEstimatePopulationSize.sh',iterations=10,years_per_generation=1,pooled_coalescence_not_explicit_migration_model=True,coal_SHA256=digest(out/'pool.coal')))

def load_context(r):
 out=ROOT/'inputs'/r['chrom'];aa=[]
 for k in range(r['context_start0']//1000000,(r['context_end0']-1)//1000000+1):
  p=out/f'block_{k:03d}.npz'
  if p.exists():
   with np.load(p) as z:aa.append({key:z[key] for key in z.files})
 if not aa:return None
 z={k:np.concatenate([q[k] for q in aa]) for k in aa[0]};ok=(z['positions']>=r['context_start0'])&(z['positions']<r['context_end0']);return {k:v[ok] for k,v in z.items()}

def markers(i):
 r=row(i);out=ROOT/'markers'/f'window_{i:05d}';out.mkdir(exist_ok=True)
 if (out/'completion.json').exists():return
 z=load_context(r);selected={};c=cfg();rank=[];counts={}
 if z is not None:
  p=z['positions'];g=z['haplotypes'];na=2*len(c['groups']['anc']);nh=2*sum(map(len,c['groups'].values()));a=np.arange(na);d=np.arange(na,nh);case,donor=(a,d) if r['target']=='anc' else (d,a);pc=g[:,case].mean(1);pd=g[:,donor].mean(1);extra=np.array([],int)
  recommend=bool(np.any((pc>.9)&((pc-np.minimum(pc,pd))>.78)))
  if recommend:extra=np.unique(np.random.default_rng(c['seed']+300+i).choice(donor,int(np.round(.1/.9*len(case))),replace=True))
  xx=g[:,np.r_[case,extra]];freq=xx.mean(1);ok=(freq>0)&(freq<1)
  sys.path.insert(0,str(B/'tools/iSAFE_candidate_localization'));import pandas as pd
  from isafe.isafeclass import iSafeClass
  if ok.sum()>=1000 and np.ptp(p[ok])>=200000:
   obj=iSafeClass(pd.DataFrame(xx[ok].astype(np.int64),index=p[ok]),300,150,1,15);obj.fire(status=False);df=obj.isafe
   present=p[z['freq_anc' if r['target']=='anc' else 'freq_der']>0]
   df=df[np.isfinite(df['isafe'])&(df['id']>=r['start0'])&(df['id']<r['end0'])&(df['freq']<.95)&df['id'].isin(present)].sort_values(['isafe','id'],ascending=[False,True])
   rank=[dict(position1=int(v['id'])+1,isafe_score=float(v['isafe']),iSAFE_input_frequency=float(v['freq'])) for _,v in df.head(20).iterrows()]
   if rank:selected['native_default_top1_iSAFE']=rank[0]
  counts=dict(context_polarized_SNPs=len(p),iSAFE_segregating_SNPs=int(ok.sum()),adaptive_donor_used=recommend,donor_haplotypes_added=len(extra),central_ranked=len(rank))
  central=(p>=r['start0'])&(p<r['end0']);fa,fd=z['freq_anc'],z['freq_der'];num=(fa-fd)**2-fa*(1-fa)/(z['called_anc']-1)-fd*(1-fd)/(z['called_der']-1);den=fa*(1-fd)+fd*(1-fa);fst=np.divide(num,den,out=np.full(len(p),np.nan),where=den>0);jj=np.flatnonzero(central&np.isfinite(fst))
  if len(jj):j=sorted(jj,key=lambda j:(-fst[j],p[j]))[0];selected['maximum_Hudson_FST_sensitivity']=dict(position1=int(p[j])+1,Hudson_FST=float(fst[j]))
  for m,x in selected.items():
   j=int(np.searchsorted(p,x['position1']-1));x.update(REF=str(z['REF'][j]),ALT=str(z['ALT'][j]),ancestral_proxy=str(z['ALT'][j] if z['flip'][j] else z['REF'][j]),dated_derived_base=str(z['REF'][j] if z['flip'][j] else z['ALT'][j]),observed_derived_frequency_anc=float(fa[j]),observed_derived_frequency_der=float(fd[j]),target_derived_frequency=float(fa[j] if r['target']=='anc' else fd[j]),candidate_not_known_causal=True)
 write(out/'completion.json',dict(state='complete',window=r,markers=selected,top20=rank,counts=counts,missing_reason=None if 'native_default_top1_iSAFE' in selected else 'NoeligibledefaultiSAFEcandidate;noagemotivatedreplacement'))

def newick_branch(text,carriers):
 tokens=re.findall(r'\(|\)|,|:|;|[^\s(),:;]+',text);at=0;nodes=[]
 def parse():
  nonlocal at
  children=[];label=None
  if tokens[at]=='(':
   at+=1;children=[parse()]
   while tokens[at]==',':at+=1;children.append(parse())
   assert tokens[at]==')';at+=1
   if tokens[at] not in [':',',',')',';']:label=tokens[at];at+=1
  else:label=tokens[at];at+=1
  length=0.
  if tokens[at]==':':at+=1;length=float(tokens[at]);at+=1
  ids=frozenset().union(*(nodes[j]['ids'] for j in children)) if children else frozenset([int(label)])
  height=max((nodes[j]['height']+nodes[j]['length'] for j in children),default=0.)
  idx=len(nodes);nodes.append(dict(children=children,length=length,ids=ids,height=height));return idx
 root=parse();assert tokens[at]==';';matches=[j for j,n in enumerate(nodes) if n['ids']==frozenset(carriers)]
 if len(matches)!=1:return None
 j=matches[0]
 if j==root:return None
 parent=next(n for n in nodes if j in n['children']);return nodes[j]['height'],parent['height']

def open_text(p):
 return gzip.open(str(p)+'.gz','rt') if not Path(p).exists() and Path(str(p)+'.gz').exists() else Path(p).open()

def mutation_rows(i):
 p=ROOT/'coalescence'/f'pool_chr{i}.mut'
 with open_text(p) as f:return {int(r['pos_of_snp']):r for r in csv.DictReader(f,delimiter=';')}

def mapping_ok(q):
 return bool(q is not None and q['is_not_mapping']=='0' and q['is_flipped']=='0' and re.fullmatch(r'\d+',q['branch_indices'].strip()) is not None and np.isfinite([float(q['age_begin']),float(q['age_end'])]).all() and float(q['age_end'])>=float(q['age_begin'])>=0)
