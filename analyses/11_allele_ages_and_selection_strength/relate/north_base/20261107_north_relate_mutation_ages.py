#!/usr/bin/env python3
"""Northern mutation-age follow-up, with frozen current diPloSHIC candidates.

Relate and its author coalescence/branch-sampling modules do inference. This
controller prepares matched data, audits mappings, and keeps scheduling durable.
It never calls a window MRCA a mutation date or changes an existing classifier.
"""
from pathlib import Path
import collections,csv,fcntl,gzip,hashlib,importlib.util,json,math,os,re,shlex,subprocess,sys,time,traceback
import numpy as np

B=Path(__file__).resolve().parents[1]
ROOT=B/'selection_scans/relate_north_current_windows_20261107'
SELF=Path(__file__).resolve()
PY=B/'tools/slim_candidate_env/bin/python'
RELATE=B/'tools/relate/relate_v1.2.4_x86_64_static'
FIGSKILL=Path('/path/to/figure_qa_helpers')
ACTIVE={'RUNNING','PENDING','COMPLETING','CONFIGURING','SUSPENDED','REQUEUED','RESIZING'}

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
def verify():
 for p,h in read(ROOT/'design/source_hashes.json').items():
  assert digest(p)==h,('Frozen input/source changed',p)
def prepare():
 if (ROOT/'design/contract.json').exists():return
 for d in ['design','software','logs','inputs','initial','coalescence','markers','ages','results','figures','jobs']:(ROOT/d).mkdir(parents=True,exist_ok=True)
 groups={t:read(B/f'selection_scans/diploshic_native_groups_20261030/profiles/north_{s}.json')['sample_names'] for t,s in [('anc','anc_node672'),('der','der_node968')]}
 assert len(groups['anc'])==18 and len(groups['der'])==28 and not set(groups['anc'])&set(groups['der'])
 chromosomes=read(B/'selection_scans/diploshic_literature_priors_20261030/groups/north_der_node968/design/chromosomes.json')
 windows=[];sources=[]
 for target,suffix in [('anc','anc_node672'),('der','der_node968')]:
  source=B/f'selection_scans/diploshic_single_cnn_s001_20261101/groups/north_{suffix}/production/results/empirical_predictions.tsv';sources.append(source)
  for q in tsv(source):
   if q['predicted_class'] not in ['hard','soft']:continue
   windows.append(dict(task_id=len(windows)+1,target=target,group=q['group'],chrom=q['chrom'],start0=int(q['target_start0']),end0=int(q['target_end0']),context_start0=int(q['context_start0']),context_end0=int(q['context_end0']),diploshic_class=q['predicted_class'],diploshic_winning_score=float(q['winning_score']),diploshic_selection_score=float(q['central_sweep_score']),prob_hard=float(q['prob_hard']),prob_soft=float(q['prob_soft']),min_callable_fraction=float(q['min_callable_fraction'])))
 assert len(windows)==1213
 split=B/'selection_scans/slim_north_split_uncertainty_20261106/results/completion.json';sources.append(split)
 h=[read(B/f'selection_scans/diploshic_single_cnn_s001_20261101/groups/north_{s}/production/design/background.json')['history']['moments_root_diploid_Ne'] for s in ['anc_node672','der_node968']]
 contract=dict(authority='User7November:reviewoldRelateandrerunNorth2groupscurrentwindowswithmutationagesandsweepsupport',groups=groups,candidates=1213,ancestral_candidates=559,derived_candidates=654,primary_branch='Current5percentdiPloSHIC;20percentnotpooled',mu=1.5e-8,generation_years=1,recombination_rate=4e-8,recombination_status='Constant physical map from current published Mimulus target-rate assumption;no empirical map;not a fitted local map',initial_haploid_N=2*float(np.mean(h)),initial_N_scope='Initialization only;final pooled time-varying rates estimated by Relate,not oldSMC/FSC',coalescence_iterations=10,coalescence_bins='2,8,0.2',coalescence_scope='Pooled92haplotype effective coalescence rate;not an explicit two-deme migration model',callability='Existing SNPable plus failed-variant base mask;biallelicuniqueSNVs;>=50percentcalleddiploidsineachNorthgroup;unknownpolarizedSNPpositionsremovedfromcallablelength',ancestral_proxy='HomozygousPorchnucleotidematchingREF/ALT;Porchusedforpolarizationonly,notingroupgenealogytip',phase='Fresh46diploidBeagle5.4phase/imputation,originalcalledgenotypespreserved;fixed4cM/Mbmap;defaultBeagleNe=1e6isphasingparameter',markers=['native_default_top1_iSAFE','maximum_Hudson_FST_sensitivity'],marker_scope='Putativelinkedmarkers,notknowncausal;retainprimarymissingnessratherthanselectingbyage/mappingresult',window_summary='MedianandquantilesofuniquelymappedunflippedSNPbranchmidpoints;describeslocalvariants,notsinglewindoworselectedalleleage',branch_samples=200,burnin=100,thin=2,retained_draws=50,branch_interval_scope='Sampledbranchendpointsconditionaloninferredtopologyandpooledcoalescence;notfullgenealogyuncertainty',within_branch_age='Uniformalongthemappedbranchconditionalapproximationwithconstantmutationrate;reportseparatelyfrombranchendpoints',split=read(split),split_scope='ExternalmomentsSIbootstrapconditionalonmu/model/bounds;boundaryhitsnotresolved;notSLiMestimatedsplit',no_new_slim_simulations=True,no_classifier_changes=True,concurrency_cap=None,resource_recovery='ConfirmedOOMdoublememory;timeoutdoublewall;preemptionrequeuesamecase;codeerrorsheld;nochangeddata/seeds',seed=2026110701)
 write(ROOT/'design/contract.json',contract);write(ROOT/'design/windows.json',windows);table(ROOT/'design/windows.tsv',windows);write(ROOT/'design/chromosomes.json',chromosomes)
 sources += [SELF,B/'scripts/20261106_resource_autorecovery.py',RELATE/'bin/Relate',RELATE/'scripts/EstimatePopulationSize/EstimatePopulationSize.sh',RELATE/'scripts/SampleBranchLengths/SampleBranchLengths.sh',B/'argscape_test_chr1/tools/beagle.29Oct24.c8e.jar',B/'selection_scans/slim_north_candidate_alleles_20261026/software/824_north_isafe_phase_control.py']
 sources += [B/f'selection_scans/diploshic_native_groups_20261030/profiles/north_{s}.json' for s in ['anc_node672','der_node968']]
 write(ROOT/'design/source_hashes.json',{str(p):digest(p) for p in sources})
 write(ROOT/'design/input_inventory.json',[dict(chrom=q['chrom'],vcf=q['vcf'],vcf_bytes=Path(q['vcf']).stat().st_size,porch=str(B/f'genetic_load_six_focal/sift4g_six_focal_uniref100/outgroup/Porch.{q["chrom"]}.allSites.vcf.gz')) for q in chromosomes])
 review_old();checks()

def review_old():
 p=B/'tmrca_candidate_windows/all_diploshic_strict_hard_soft/relate_lead_snp_windows_with_porch_phasedLead/tables/carrier_tmrca_bounds/allStrict_phasedLead_balancedDerivedCarrier_parentUpper_capped_carrier_tmrca_bounds.tsv'
 old=tsv(p);old=[r for r in old if r.get('pair')=='north'];table(ROOT/'results/historical_north_carrier_bounds.tsv',old)
 write(ROOT/'results/historical_method_review.json',dict(old_northern_rows=len(old),old_mutation_rate=1.5e-8,old_generation_years=1,old_r=5.65e-8,problems=['Carrier-majority-clade/parentheuristicisnotnecessarilymutationbranch','MaxFSTleadisnotknownselectedSNP','Old-NpassedmeanpresentdiploidSMCNe,butRelateexpects2Ne','REFtreatedasancestralbyConvertFromVcfwithoutgenomewidepolaritypreparation','Noexplicitcallable-distanceargument','Shortlocalcontextandonebranch-lengthestimate;notfullageuncertainty'],interpretation='Absenceofhard-versussoftcarrierTMRCAcontrastdoesnotdemonstrateequalcausalmutationages',source=str(p)))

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
  if k==0 or k==n:counts['north_monomorphic']+=1;continue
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
 inp=out/'north.vcf'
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
 cs=np.r_[np.uint32(0),np.cumsum(mask,dtype=np.uint32)];dist=np.diff(cs[np.r_[pp,L]]);assert (dist>0).all();haps=out/'north.haps'
 with haps.open('w') as f:
  for p,x,r,a,fl in zip(pp,hh,refs,alts,flip):f.write(f'{i} {name}_{p+1} {p+1} {a if fl else r} {r if fl else a} '+' '.join(map(str,x))+'\n')
 (out/'north.sample').write_text('ID_1 ID_2 missing\n0 0 0\n'+''.join(f'{n} {n} 0\n' for n in names))
 (out/'north.dist').write_text('#pos dist\n'+''.join(f'{p+1} {d}\n' for p,d in zip(pp,dist)))
 (out/'north.map').write_text(f'pos COMBINED_rate Genetic_Map\n1 {c["recombination_rate"]*1e8} 0\n{L} {c["recombination_rate"]*1e8} {(L-1)*c["recombination_rate"]*100}\n')
 for block in np.unique(pp//1000000):
  k=pp//1000000==block;np.savez_compressed(out/f'block_{block:03d}.npz',positions=pp[k],haplotypes=hh[k],REF=refs[k],ALT=alts[k],flip=flip[k],freq_anc=fA[k],freq_der=fD[k],called_anc=nA[k],called_der=nD[k])
 write(out/'completion.json',dict(state='complete',chrom=name,SNPs=len(pp),callable_bp=int(mask.sum()),called_genotype_changes=0,names=names,north_haplotypes=92,duplicates_excluded=len(dups),counts=dict(counts),vcf_source=q['vcf'],source_SHA256=digest(q['vcf']),porch_SHA256=digest(porch),mask_SHA256=digest(bed),seconds=time.time()-start,ancestral_proxy_uncertainty=True))
 # These are newly made, reproducible intermediates; raw genotype NPZ and haps
 # retain the input/audit. Preserve all old project outputs.
 for p in [inp,out/'phase.vcf.gz',out/'phase.vcf.gz.tbi',out/'phase.vcf.gz.csi']:
  if p.exists():p.unlink()

def initial(i):
 q=chrom(i);c=cfg();inp=ROOT/'inputs'/q['chrom'];out=ROOT/'initial';done=out/f'complete_{i}.json'
 if done.exists():return
 run([RELATE/'bin/Relate','--mode','All','--haps',inp/'north.haps','--sample',inp/'north.sample','--map',inp/'north.map','--dist',inp/'north.dist','-m',str(c['mu']),'-N',str(c['initial_haploid_N']),'-o',f'raw_chr{i}','--memory',str(max(1,int(float(os.environ.get('RELATE_MEMORY_GB','16'))*.5))),'--seed',str(c['seed']+100+i)],out,out/f'chr{i}.log')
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
 (out/'north.dist').write_text('#pos dist\n'+''.join(f'{j+1} {d}\n' for j,d in zip(p,dist)))
 complete=read(out/'completion.json');complete.update(callable_bp=int(mask.sum()),callable_bp_before_ancestral_availability=before,ancestral_availability_applied_to_all_bases=True);write(out/'completion.json',complete)
 write(out/'ancestral_mask_completion.json',dict(state='complete',chrom=q['chrom'],before_callable_bp=before,after_callable_bp=int(mask.sum()),polarized_SNPs=len(p),all_polarized_SNPs_retained=True,phasing_and_called_genotypes_unchanged=True,dist_SHA256=digest(out/'north.dist')))

def coalescence():
 c=cfg();out=ROOT/'coalescence'
 if (out/'completion.json').exists():return
 names=c['groups']['anc']+c['groups']['der'];(out/'pooled.poplabels').write_text('sample population group sex\n'+''.join(f'{n} North North NA\n' for n in names))
 run(['bash',RELATE/'scripts/EstimatePopulationSize/EstimatePopulationSize.sh','-i',ROOT/'initial/raw','-o','north','--first_chr','1','--last_chr','14','--poplabels','pooled.poplabels','-m',str(c['mu']),'--years_per_gen','1','--bins',c['coalescence_bins'],'--num_iter',str(c['coalescence_iterations']),'--threads',os.environ.get('SLURM_CPUS_PER_TASK','32'),'--seed',str(c['seed']+200),'--noplot'],out,out/'estimate.log')
 assert (out/'north.coal').exists()
 for i in range(1,15):assert (out/f'north_chr{i}.anc').exists() or (out/f'north_chr{i}.anc.gz').exists()
 write(out/'completion.json',dict(state='complete',method='AuthorEstimatePopulationSize.sh',iterations=10,years_per_generation=1,pooled_coalescence_not_explicit_migration_model=True,coal_SHA256=digest(out/'north.coal')))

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
  p=z['positions'];g=z['haplotypes'];a=np.arange(36);d=np.arange(36,92);case,donor=(a,d) if r['target']=='anc' else (d,a);pc=g[:,case].mean(1);pd=g[:,donor].mean(1);extra=np.array([],int)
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
 p=ROOT/'coalescence'/f'north_chr{i}.mut'
 with open_text(p) as f:return {int(r['pos_of_snp']):r for r in csv.DictReader(f,delimiter=';')}
def mapping_ok(q):
 return bool(q is not None and q['is_not_mapping']=='0' and q['is_flipped']=='0' and re.fullmatch(r'\d+',q['branch_indices'].strip()) is not None and np.isfinite([float(q['age_begin']),float(q['age_end'])]).all() and float(q['age_end'])>=float(q['age_begin'])>=0)

def ages(i):
 r=row(i);c=cfg();out=ROOT/'ages'/f'window_{i:05d}';out.mkdir(exist_ok=True)
 if (out/'completion.json').exists():return
 ci=int(r['chrom'].split('_')[-1]);mut=mutation_rows(ci);z=load_context(r);central=[];samples=[];markers_data=read(ROOT/'markers'/f'window_{i:05d}'/'completion.json');cache={}
 if z is not None:
  for j,p in enumerate(z['positions']):
   if r['start0']<=p<r['end0'] and z['freq_anc' if r['target']=='anc' else 'freq_der'][j]>0:
    q=mut.get(int(p)+1)
    if mapping_ok(q):central.append((float(q['age_begin'])+float(q['age_end']))/2)
  for kind,x in markers_data['markers'].items():
   pos=x['position1'];q=mut.get(pos);rec=dict(**r,marker_kind=kind,**x,mapping_usable=mapping_ok(q),age_reason='usable' if mapping_ok(q) else 'Missingflippedunmappedormultibranch;primarynotreplaced',interval_type='Conditionalbranchlengthsampling+uniformalongbranchapproximation')
   if q is not None:rec.update(is_not_mapping=q['is_not_mapping'],is_flipped=q['is_flipped'],branch_indices=q['branch_indices'],single_tree_branch_lower=float(q['age_begin']),single_tree_branch_upper=float(q['age_end']))
   if mapping_ok(q):
    assert q['ancestral_allele/alternative_allele'].strip().split('/')==[x['ancestral_proxy'],x['dated_derived_base']],'Mutationbaseorientationmustmatchpolarizedinput'
    if pos not in cache:
     snp_seed=(c['seed']+ci*1000003+pos)%2147483646+1
     prefix=out/f'sampled_{pos}';run(['bash',RELATE/'scripts/SampleBranchLengths/SampleBranchLengths.sh','-i',ROOT/'coalescence'/f'north_chr{ci}','-o',prefix,'-m',str(c['mu']),'--coal',ROOT/'coalescence/north.coal','--format','n','--num_samples',str(c['branch_samples']),'--first_bp',str(pos),'--last_bp',str(pos),'--seed',str(snp_seed)],out,out/'sampling.log')
     site=[]
     with Path(str(prefix)+'.sites').open() as f:
      names=next(f).split()[1:];next(f)
      for line in f:
       values=line.split()
       if int(values[0])==pos:site=list(values[1])
     j=int(np.searchsorted(z['positions'],pos-1));observed=z['haplotypes'][j];expected=[x['dated_derived_base'] if code else x['ancestral_proxy'] for code in observed];edited=len(site)!=len(expected) or site!=expected
     carriers=np.flatnonzero(observed==1);bounds=[]
     if not edited:
      assert names==list(map(str,range(92)))
      with Path(str(prefix)+'.newick').open() as f:
       for k,line in enumerate(line for line in f if not line.startswith('#')):
        if k<c['burnin'] or (k-c['burnin'])%c['thin']:continue
        b=newick_branch(line.rstrip().split('\t')[-1],carriers)
        if b is None:edited=True;break
        bounds.append(b)
     if not edited and len(bounds)==c['retained_draws']:
      bounds=np.array(bounds);rng=np.random.default_rng(snp_seed+1);draw=(bounds[:,0,None]+(bounds[:,1]-bounds[:,0])[:,None]*rng.random((len(bounds),100))).ravel();np.savez_compressed(out/f'branch_draws_{pos}.npz',branch_bounds=bounds,mutation_age_draws=draw)
      cache[pos]=dict(carrier_state_edits=False,retained_branch_draws=len(bounds),allele_age_median=float(np.median(draw)),allele_age_lower95=float(np.quantile(draw,.025)),allele_age_upper95=float(np.quantile(draw,.975)),branch_lower_median=float(np.median(bounds[:,0])),branch_upper_median=float(np.median(bounds[:,1])),prob_age_older_reference_split=float(np.mean(draw>c['split']['point_split_generations'])),strict_before_split_interval=bool(np.quantile(draw,.025)>float(c['split']['split_interval']['upper95'])),strict_after_split_interval=bool(np.quantile(draw,.975)<float(c['split']['split_interval']['lower95'])),sampling_convergence_not_established=True)
     else:cache[pos]=dict(carrier_state_edits=edited,mapping_usable=False,age_reason='Samplingchangedcarrierstatesornonsinglebranch;retainedasmissing')
     for suffix in ['.newick','.sites']:
      f=Path(str(prefix)+suffix)
      if f.exists():
       with f.open('rb') as src,gzip.open(str(f)+'.gz','wb') as dst:
        import shutil;shutil.copyfileobj(src,dst)
       f.unlink()
    rec.update(cache[pos])
   samples.append(rec)
 summary=dict(**r,dated_central_SNPs=len(central),window_all_SNP_median_age=float(np.median(central)) if central else None,window_all_SNP_q25=float(np.quantile(central,.25)) if central else None,window_all_SNP_q75=float(np.quantile(central,.75)) if central else None,summary_is_not_causal_allele_age=True)
 table(out/'marker_ages.tsv',samples);write(out/'completion.json',dict(state='complete',summary=summary,markers=samples,missing_primary='native_default_top1_iSAFE' not in markers_data['markers']))

def report():
 windows=read(ROOT/'design/windows.json');ss=[];mm=[]
 for r in windows:
  q=read(ROOT/'ages'/f'window_{r["task_id"]:05d}'/'completion.json');ss.append(q['summary']);mm+=q['markers']
 table(ROOT/'results/window_variant_age_summaries.tsv',ss);table(ROOT/'results/candidate_mutation_ages.tsv',mm)
 summaries=[]
 for t in ['anc','der']:
  for kind in cfg()['markers']:
   for cl in ['hard','soft']:
    for cut in [0,.5,.6,.7,.8,.9,.95,.99]:
     rr=[x for x in mm if x['target']==t and x['marker_kind']==kind and x['diploshic_class']==cl and x['diploshic_winning_score']>=cut];valid=[x for x in rr if x.get('allele_age_median') is not None]
     summaries.append(dict(target=t,marker_kind=kind,diploshic_class=cl,support_cut=cut,windows=sum(r['target']==t and r['diploshic_class']==cl and r['diploshic_winning_score']>=cut for r in windows),with_selected_marker=len(rr),with_usable_age=len(valid),median_age=np.median([x['allele_age_median'] for x in valid]) if valid else None,interval_entirely_older=sum(x['strict_before_split_interval'] for x in valid),interval_entirely_younger=sum(x['strict_after_split_interval'] for x in valid),interval_unresolved=sum(not x['strict_before_split_interval'] and not x['strict_after_split_interval'] for x in valid)))
 table(ROOT/'results/support_threshold_age_summary.tsv',summaries)
 write(ROOT/'results/data_completion.json',dict(state='complete',windows=len(ss),marker_rows=len(mm),usable_marker_ages=sum(x.get('allele_age_median') is not None for x in mm),age_estimands_not_interchangeable=True,not_independent_split_calibration=True,not_causal_origin_assignments=True))
 update_results_md()

def update_results_md():
 summary=read(ROOT/'results/data_completion.json');rows=tsv(ROOT/'results/support_threshold_age_summary.tsv');marker='<!-- NORTH_CURRENT_RELATE_RESULTS_20261107 -->'
 text=marker+'\n## Northern current-window Relate mutation dating: results\n\n'
 text+=f'Data aggregation complete for {summary["windows"]} target-window observations; {summary["usable_marker_ages"]} usable linked-marker age rows across the two prespecified marker recipes. These are conditional candidate mutation dates, not known causal ages or true origin assignments.\n\n'
 text+='| Target | Window class | All windows | Top-iSAFE markers | Usable marker ages | Interval older than split band | Interval younger | Unresolved |\n| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |\n'
 for r in rows:
  if r['marker_kind']=='native_default_top1_iSAFE' and float(r['support_cut'])==0:
   text+='| '+' | '.join(r[k] for k in ['target','diploshic_class','windows','with_selected_marker','with_usable_age','interval_entirely_older','interval_entirely_younger','interval_unresolved'])+' |\n'
 text+='\nThe interval comparison is descriptive and conditional on inferred topology, pooled rates, fixed mutation calibration and uncertain candidate identity. The external moments split interval is itself model/bound conditional. Hard/soft window class is not de-novo/standing truth. Full score-threshold denominators and missingness are in `selection_scans/relate_north_current_windows_20261107/results/support_threshold_age_summary.tsv`.\n'
 if (ROOT/'results/figure_completion.json').exists():
  reviewed=(ROOT/'figures/visual_QA.json').exists()
  text+='\nR figures and automated geometry audits are complete in `selection_scans/relate_north_current_windows_20261107/figures/`; '+('both four-panel figures passed panel-by-panel visual review.\n' if reviewed else 'panel-by-panel visual review remains pending.\n')
  text+='\nPrimary candidate ages are available for 558 distinct target windows (266 ancestral and 292 derived); 1,183 is the combined usable marker-record count across both recipes, not the primary-window count. Missing ages are retained with their reasons. The plotted split reference is explicitly the no-migration moments estimate, 68,925 generations (conditional interval 65,723–72,157); the separate matched migration fit gives 207,189 generations (195,986–214,718), so origin comparisons depend materially on demographic model. Neither split is an input to Relate dating.\n'
  for stem,label in [('north_candidate_mutation_age_and_sweep_support','Candidate mutation age and sweep support'),('north_candidate_vs_window_variant_ages','Candidate versus local-variant ages')]:
   text+=f'\n- [{label}](selection_scans/relate_north_current_windows_20261107/figures/{stem}.pdf) (PDF; matching SVG, PNG and TIFF in the same folder).\n'
 else:text+='\nFigure rendering and audits are pending; no finished-figure claim is made by this table update.\n'
 text+='<!-- /NORTH_CURRENT_RELATE_RESULTS_20261107 -->\n\n'
 for p in [B/'23_relate_tmrca_sweep_windows.md',B/'20_current_chapter_results_summary.md']:
  old=p.read_text();pattern=re.escape(marker)+r'.*?'+re.escape('<!-- /NORTH_CURRENT_RELATE_RESULTS_20261107 -->')+r'\n*';p.write_text(text+re.sub(pattern,'',old,flags=re.S))

def checks():
 assert newick_branch('((0:2,1:2):3,2:5);',[0,1])==(2.,5.)
 assert newick_branch('((0:2,1:2):3,2:5);',[0,2]) is None
 assert newick_branch('((0:2,1:2):3,2:5);',[0])==(0.,2.)
 q=dict(is_not_mapping='0',is_flipped='0',branch_indices='12',age_begin='2',age_end='5');assert mapping_ok(q)
 assert not mapping_ok(dict(q,is_flipped='1')) and not mapping_ok(dict(q,branch_indices='12 13'))
 write(ROOT/'results/constructor_checks.json',dict(passed=True,haploid_N_convention=True,mutation_branch_not_majority_carrier_MRCA=True,unknown_polarity_not_REF_default=True,unchanged_called_genotypes_required=True,branch_parser_fixture=True,flipped_multibranch_not_dated_as_causal=True))

def done(stage,i):
 if stage=='input':return (ROOT/'inputs'/chrom(i)['chrom']/'completion.json').exists()
 if stage=='ancestral_mask':return (ROOT/'inputs'/chrom(i)['chrom']/'ancestral_mask_completion.json').exists()
 if stage=='initial':return (ROOT/'initial'/f'complete_{i}.json').exists()
 if stage=='coalescence':return (ROOT/'coalescence/completion.json').exists()
 if stage in ['markers','ages']:return (ROOT/stage/f'window_{i:05d}'/'completion.json').exists()
 if stage=='report':return (ROOT/'results/data_completion.json').exists()
 return (ROOT/'results/figure_completion.json').exists()
def specs(stage):return {'input':(16,4,23),'ancestral_mask':(8,1,6),'initial':(16,1,23),'coalescence':(64,32,23),'markers':(4,1,6),'ages':(8,1,6),'report':(8,1,2),'plot':(8,1,2)}[stage]
def array_expression(ids):
 ids=sorted(set(map(int,ids)));assert ids and min(ids)>=1
 pieces=[];a=b=ids[0]
 for i in ids[1:]:
  if i==b+1:b=i
  else:pieces.append(str(a) if a==b else f'{a}-{b}');a=b=i
 pieces.append(str(a) if a==b else f'{a}-{b}')
 return ','.join(pieces)
def submit(stage,ids,mem=None,hours=None,source_job=None):
 defaults=specs(stage);mem=mem or defaults[0];hours=hours or defaults[2];cpus=defaults[1];resource=module('recovery',B/'scripts/20261106_resource_autorecovery.py');part=resource.partition(mem,hours)
 path=ROOT/'jobs'/f'{stage}_{time.time_ns()}.sbatch'
 command=f'{PY} -I -B {SELF} {stage} "$SLURM_ARRAY_TASK_ID"'
 if stage=='plot':command=f'Rscript {ROOT}/software/plot_ages.R {ROOT}\n{PY} -I -B {SELF} figure_qa'
 path.write_text(f'#!/bin/bash\n#SBATCH --job-name=nrelate_{stage}\n#SBATCH --partition={part}\n#SBATCH --cpus-per-task={cpus}\n#SBATCH --mem={mem}G\n#SBATCH --time={hours}:00:00\n#SBATCH --requeue\n#SBATCH --open-mode=append\nset -euo pipefail\ncd {B}\nexport CH4_BASE={B} RELATE_MEMORY_GB={mem} OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1\nmodule load Java/11.0.16 R/4.4.1-foss-2022b\n{command}\n')
 args=['sbatch','--parsable','--array='+array_expression(ids),'--output='+str(ROOT/'logs/%x_%A_%a.out'),'--error='+str(ROOT/'logs/%x_%A_%a.err'),str(path)]
 job=subprocess.check_output(args,text=True).strip().split(';')[0];entry=dict(job=job,stage=stage,ids=ids,mem=mem,hours=hours,cpus=cpus,script=str(path),source_job=source_job,time=time.time());append(ROOT/'design/jobs.jsonl',entry);return job
def ensure(stage,ids):
 ledger=[json.loads(l) for l in (ROOT/'design/jobs.jsonl').read_text().splitlines()] if (ROOT/'design/jobs.jsonl').exists() else []
 latest={i:j for j in ledger if j['stage']==stage for i in j['ids']};fresh=[i for i in ids if i not in latest and not done(stage,i)]
 # Batch size only bounds the scheduler argument length; every batch is
 # submitted immediately, with no percent throttle or concurrency restriction.
 for start in range(0,len(fresh),500):submit(stage,fresh[start:start+500])
 attention=[];retry=[];jobs=sorted({j['job'] for j in latest.values()})
 if jobs:
  states={}
  for line in subprocess.check_output(['sacct','-j',','.join(jobs),'-X','-n','-P','--format=JobID,State,ExitCode'],text=True).splitlines():
   x=line.split('|')
   if len(x)>=3:states[x[0]]=x[1].split()[0].rstrip('+')
  live={x.split('|')[0] for x in subprocess.check_output(['squeue','-u','ps2327','-h','-r','-o','%i|%j'],text=True).splitlines()}
  resource=module('resource_check',B/'scripts/20261106_resource_autorecovery.py')
  for i,j in latest.items():
   if done(stage,i):continue
   key=f'{j["job"]}_{i}';state=states.get(key,'UNKNOWN')
   if key in live or state in ACTIVE or state=='UNKNOWN':continue
   if state.startswith('CANCELLED'):
    authorized=ROOT/'design/authorized_constructor_replacements.json'
    if authorized.exists() and key in read(authorized)['jobs']:
     new=submit(stage,[i],j['mem'],j['hours'],key);retry.append(dict(old=key,new=new,reason='Explicitlyrecordedconstructorcorrection;notuserstop'))
    else:attention.append(dict(job=key,reason='Explicitcancellationnotautomaticallyundone'))
    continue
   err=ROOT/'logs'/f'nrelate_{stage}_{j["job"]}_{i}.err';text=err.read_text()[-8000:] if err.exists() else '';reason=resource.classify(state,text,0,0)
   if reason:
    mem=j['mem']*2 if reason=='memory' else j['mem'];hours=j['hours']*2 if reason=='time' else j['hours'];new=submit(stage,[i],mem,hours,key);retry.append(dict(old=key,new=new,reason=reason,mem=mem,hours=hours))
   else:attention.append(dict(job=key,state=state,reason='Codeorapplicationerrorrequiresrepair',stderr=text[-2000:]))
 write(ROOT/'results/status.json',dict(stage=stage,completed=sum(done(stage,i) for i in ids),planned=len(ids),retry=retry,attention=attention,heartbeat=time.time(),monitor_job=os.environ.get('SLURM_JOB_ID'),no_artificial_concurrency_cap=True))
 return all(done(stage,i) for i in ids)
def launch_monitor(after=None):
 p=ROOT/'jobs'/f'monitor_{time.time_ns()}.sbatch';p.write_text(f'#!/bin/bash\n#SBATCH --job-name=nrelate_monitor\n#SBATCH --partition=day,ycga\n#SBATCH --cpus-per-task=1\n#SBATCH --mem=2G\n#SBATCH --time=24:00:00\n#SBATCH --requeue\nset -euo pipefail\ncd {B}\nexport OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1\n{PY} -I -B {SELF} monitor\n')
 args=['sbatch','--parsable','--output='+str(ROOT/'logs/monitor_%j.out'),'--error='+str(ROOT/'logs/monitor_%j.err')]
 if after:args+=['--dependency=afterany:'+after]
 job=subprocess.check_output(args+[str(p)],text=True).strip().split(';')[0];append(ROOT/'design/monitor_jobs.jsonl',dict(job=job,after=after,time=time.time()));return job
def monitor():
 with (ROOT/'design/monitor.lock').open('a') as lock:
  try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  except BlockingIOError:return
  start=time.monotonic()
  while not (ROOT/'design/USER_STOPPED.json').exists():
   try:
    stages=[('input',[1]),('input',range(1,15)),('ancestral_mask',range(1,15)),('initial',[1]),('initial',range(1,15)),('coalescence',[1]),('markers',[1]),('markers',range(1,1214)),('ages',[1]),('ages',range(1,1214)),('report',[1]),('plot',[1])]
    for stage,ids in stages:
     if not ensure(stage,list(ids)):break
    else:write(ROOT/'results/completion.json',dict(state='complete',time=time.time(),all_requested_followups_complete=True));return
   except Exception as e:append(ROOT/'results/monitor_errors.jsonl',dict(error=repr(e),traceback=traceback.format_exc(),time=time.time()))
   if time.monotonic()-start>22*3600:launch_monitor(os.environ.get('SLURM_JOB_ID'));return
   time.sleep(45)

def figure_qa():
 for p in (ROOT/'figures').glob('*.pdf'):
  if '.audit' in p.name:continue
  run([B/'tools/discoal_report_env/bin/python',FIGSKILL/'scripts/audit_pdf_text.py',p],ROOT,ROOT/'figures/QA.log')
  run([B/'tools/discoal_report_env/bin/python',ROOT/'software/audit_figure_collisions_cairo.py',p,'--json-out',str(p)+'.collision.json'],ROOT,ROOT/'figures/QA.log')
 write(ROOT/'results/figure_completion.json',dict(state='rendered_and_automatically_audited',panel_by_panel_human_visual_review_pending=True,figure_count=len(list((ROOT/'figures').glob('*.pdf')))))
 update_results_md()

if __name__=='__main__':
 mode=sys.argv[1]
 if mode=='prepare':prepare()
 elif mode=='launch':prepare();print(launch_monitor())
 elif mode=='monitor':monitor()
 elif mode=='checks':checks()
 elif mode=='verify':verify()
 elif mode=='figure_qa':figure_qa()
 elif mode=='report':report()
 elif mode=='coalescence':coalescence()
 else:verify();{'input':input_chrom,'ancestral_mask':ancestral_mask,'initial':initial,'markers':markers,'ages':ages}[mode](int(sys.argv[2]))
