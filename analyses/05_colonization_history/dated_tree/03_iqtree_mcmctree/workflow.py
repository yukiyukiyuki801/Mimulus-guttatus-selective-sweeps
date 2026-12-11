#!/usr/bin/env python3
"""Author IQ2MC workflow on the existing 500-gene sample/topology contract."""
from pathlib import Path
from io import StringIO
import csv,fcntl,hashlib,json,math,os,re,shutil,struct,subprocess,sys,time,traceback
import numpy as np
from Bio import Phylo,SeqIO
from scipy.stats import gamma,lognorm

ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parents[1]
SRC=BASE/'phylogeny_dating/recent_guttatus_coalescent_20261023/restored_taxa_fixed_topology_20261030'
SELF=Path(__file__).resolve()
PY=BASE/'phylogeny_dating/recent_guttatus_coalescent_20261023/software/whatshap_env/bin/python'
DPY=BASE/'phylogeny_dating/recent_guttatus_coalescent_20261023/software/diagnostics_env/bin/python'
IQ=BASE/'tools/iqtree3_3.1.4/iqtree-3.1.4-Linux-intel/bin/iqtree3'
MC=BASE/'tools/iq2mc_paml_20261107/src/mcmctree'
ACTIVE={'RUNNING','PENDING','COMPLETING','CONFIGURING','REQUEUED','RESIZING','SUSPENDED'}

def read(p):return json.loads(Path(p).read_text())
def write(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+f'.{os.getpid()}.tmp');t.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n');t.replace(p)
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for x in iter(lambda:f.read(4*1024*1024),b''):h.update(x)
 return h.hexdigest()
def command(args,**kw):return subprocess.check_output(list(map(str,args)),text=True,stderr=subprocess.STDOUT,**kw)
def table(p,rows):
 if not rows:return
 with open(p,'w') as f:
  w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)),delimiter='\t');w.writeheader();w.writerows(rows)
def stopped():return (ROOT/'design/USER_STOPPED.json').exists()
def seed(key):return 1+int(hashlib.sha256(('iq2mc_20261107_'+key).encode()).hexdigest()[:12],16)%2000000000
def signature(t):
 return {frozenset(x.name for x in n.get_terminals()) for n in t.get_nonterminals()}
def rooted(t,outgroup=None):
 if outgroup:t.root_with_outgroup(outgroup)
 return t
def bare_newick(t,labels=None):
 labels=labels or {}
 def rec(n):
  if n.is_terminal():
   assert re.fullmatch(r'[A-Za-z0-9_.-]+',n.name);return n.name
  return '('+','.join(rec(c) for c in n.clades)+')'+("'"+labels[n]+"'" if n in labels else '')
 return rec(t.root)+';\n'
def gamma_calibrations():
 result=[]
 for name,median,sd in [('complexSplitAge',.674,.5),('tilingiiComplexAge',.382,.35)]:
  mean=median*math.exp(sd*sd/2);shape=1/math.expm1(sd*sd);rate=shape/mean
  result.append(dict(id=name,published_point_Ma=median,BEAST_logSD=sd,gamma_shape=shape,gamma_rate_per_Ma=rate,density=f'G({shape:.12g},{rate:.12g})',matched_moments=dict(mean_Ma=mean,variance_Ma2=mean*mean*math.expm1(sd*sd)),gamma_95_Ma=gamma.ppf([.025,.975],shape,scale=1/rate).tolist(),BEAST_log_normal_95_Ma=lognorm.ppf([.025,.975],sd,scale=median).tolist(),source='https://doi.org/10.1111/evo.14105',secondary_rate_based=True,independent_fossil=False,spread_is_analyst_broadened=True))
 return result

def prepare():
 if (ROOT/'inputs/completion.json').exists():return
 samples=list(csv.DictReader((SRC/'design/samples.tsv').open(),delimiter='\t'))
 seqs={s.id:str(s.seq).upper() for s in SeqIO.parse(SRC/'concatenated_full_CDS.fa','fasta')}
 assert len(seqs)==135 and set(seqs)=={x['sequence_id'] for x in samples}
 lengths={len(s) for s in seqs.values()};assert lengths=={731595}
 assert all(set(s)<=set('ACGTNRYKMSWBDHV?-') for s in seqs.values())
 genes=list(csv.DictReader((SRC/'design/selected_gene_metadata.tsv').open(),delimiter='\t'))
 assert len(genes)==500 and sum(int(x['length_bp']) for x in genes)==731595
 t=Phylo.read(SRC/'design/fixed_individual_topology.nwk','newick');rooted(t,'Porch')
 assert {n.name for n in t.get_terminals()}==set(seqs)
 assert all(len(n.clades)==2 for n in t.get_nonterminals())
 (ROOT/'inputs/topology135.nwk').write_text(bare_newick(t))
 dest=ROOT/'inputs/alignment135.fa'
 if not dest.exists():dest.symlink_to(SRC/'concatenated_full_CDS.fa')
 t.prune('Porch');assert len(t.get_terminals())==134
 (ROOT/'inputs/topology134.nwk').write_text(bare_newick(t))
 with (ROOT/'inputs/alignment134.fa').open('w') as f:
  for name,s in seqs.items():
   if name=='Porch':continue
   f.write('>'+name+'\n'+s+'\n')
 partitions='#nexus\nbegin sets;\ncharset codon12=1-731595\\3 2-731595\\3;\ncharset codon3=3-731595\\3;\ncharpartition codons=GTR+F+G4:codon12,GTR+F+G4:codon3;\nend;\n'
 (ROOT/'inputs/partitions.nex').write_text(partitions)
 shutil.copyfile(SRC/'design/samples.tsv',ROOT/'inputs/samples135.tsv')
 group={x['sequence_id'] for x in samples if x['species_label'] in ['TILI','MINOR','CAESPITOSA']};assert len(group)==28
 assert {n.name for n in t.common_ancestor(group).get_terminals()}==group
 cals=gamma_calibrations();cals[0]['members']=sorted(set(seqs)-{'Porch'});cals[1]['members']=sorted(group)
 write(ROOT/'design/calibrations.json',cals)
 labels={t.root:cals[0]['density'],t.common_ancestor(group):cals[1]['density']}
 (ROOT/'inputs/calibrated134_initial.tre').write_text('134 1\n'+bare_newick(t,labels))
 groups={k:sorted(x['sequence_id'] for x in samples if x['broad_clade']==k) for k in ['northern','coastal','southern']}
 groups['guttatus']=sorted(x['sequence_id'] for x in samples if x['species_label']=='guttatus')
 for group in sorted({x['population_group'] for x in samples if x['species_label']=='guttatus'}):groups[group]=sorted(x['sequence_id'] for x in samples if x['population_group']==group)
 write(ROOT/'design/report_groups.json',groups)
 paths=[SRC/'concatenated_full_CDS.fa',SRC/'design/fixed_individual_topology.nwk',SRC/'design/samples.tsv',SRC/'design/selected_gene_metadata.tsv',IQ,MC]+list((ROOT/'inputs').glob('*'))
 write(ROOT/'design/input_hashes.json',{str(p):sha(p) for p in paths if p.is_file()})
 write(ROOT/'inputs/completion.json',dict(species_counts=dict(__import__('collections').Counter(x['species_label'] for x in samples)),genes=500,sites=731595,ML_samples=135,dating_samples=134,Porch='Rooting only; no age calibration assigned to Porch',gut_clades=22,retained_invariants=True,LD_pruning=False,ASC=False,fixed_old_guttatus_topology=True,calibration_membership_pass=True))

def verify():
 for p,h in read(ROOT/'design/input_hashes.json').items():assert sha(p)==h,('Frozen input changed',p)
def cases():return read(ROOT/'design/cases.json') if (ROOT/'design/cases.json').exists() else []
def complete(c):return ROOT/'runs'/c['key']/'completion.json'
def add_cases(new):
 old=cases();keys={x['key'] for x in old}
 for c in new:
  if c['key'] not in keys:c.update(index=len(old)+1,seed=seed(c['key']));old.append(c);keys.add(c['key'])
 write(ROOT/'design/cases.json',old);return old
def submit(indices,memory=64,hours=12,attempt=0):
 assert not stopped()
 if not indices:return
 cc=cases();stage=cc[indices[0]-1]['stage'];assert all(cc[i-1]['stage']==stage for i in indices)
 cpus=32 if stage in ['ML135','Hessian134'] else 2 if stage=='collect' else 1
 partition='day,ycga' if hours<=24 else 'week,ycga_long'
 if memory>500:partition='bigmem,ycga_bigmem'
 wrap=f'export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1\nexec {PY} -B {SELF} worker "$SLURM_ARRAY_TASK_ID"'
 args=['sbatch','--parsable','--account=coughlan',f'--partition={partition}',f'--cpus-per-task={cpus}',f'--mem={memory}G',f'--time={hours}:00:00',f'--array={",".join(map(str,indices))}',f'--job-name=iq2mc_{stage}',f'--output={ROOT}/logs/%x_%A_%a.out',f'--error={ROOT}/logs/%x_%A_%a.err',f'--export=ALL,IQ2MC_ATTEMPT={attempt}','--wrap',wrap]
 job=command(args).strip().split(';')[0];jobs=read(ROOT/'design/jobs.json') if (ROOT/'design/jobs.json').exists() else []
 jobs.append(dict(job=job,indices=indices,stage=stage,memory_GB=memory,hours=hours,cpus=cpus,attempt=attempt,time=time.time()));write(ROOT/'design/jobs.json',jobs)
 return job
def ensure(new,memory=64,hours=12):
 cc=add_cases(new);wanted={x['key'] for x in new};known={i for j in (read(ROOT/'design/jobs.json') if (ROOT/'design/jobs.json').exists() else []) for i in j['indices']}
 return submit([c['index'] for c in cc if c['key'] in wanted and c['index'] not in known and not complete(c).exists()],memory,hours)
def run(args,cwd,log):
 with open(log,'a') as f:
  f.write(json.dumps(list(map(str,args)))+'\n');f.flush();p=subprocess.run(list(map(str,args)),cwd=cwd,stdout=f,stderr=subprocess.STDOUT)
 if p.returncode:raise RuntimeError(f'Application exit {p.returncode}; inspect {log}')

def hessian_audit(path):
 lines=[x.strip() for x in path.read_text().splitlines() if x.strip()];j=0;parts=[]
 while j<len(lines):
  n=int(lines[j]);assert n==134;j+=1
  tree=Phylo.read(StringIO(lines[j]),'newick');j+=1;assert len(tree.get_terminals())==134
  nb=2*n-3;branch=np.fromstring(lines[j],sep=' ');j+=1;gradient=np.fromstring(lines[j],sep=' ');j+=1
  assert len(branch)==nb and len(gradient)==nb and lines[j]=='Hessian';j+=1
  h=np.array([np.fromstring(lines[j+i],sep=' ') for i in range(nb)]);j+=nb
  assert h.shape==(nb,nb) and np.isfinite(h).all() and np.isfinite(branch).all() and np.isfinite(gradient).all() and (branch>0).all()
  assert np.allclose(h,h.T,rtol=1e-5,atol=1e-3)
  eig=np.linalg.eigvalsh((h+h.T)/2);tolerance=max(1e-6,abs(eig[0])*1e-7)
  parts.append(dict(tips=n,branches=nb,near_zero_branches=int((branch<1e-5).sum()),minimum_eigenvalue=float(eig[0]),maximum_eigenvalue=float(eig[-1]),material_positive_curvature=bool(eig[-1]>tolerance),gradient_max_abs=float(np.abs(gradient).max()),finite_symmetric=True))
 assert len(parts)==2
 return dict(partitions=parts,finite_symmetric=True,requires_boundary_review=any(x['material_positive_curvature'] for x in parts))

def prepare_mcmc():
 if (ROOT/'MCMCTree/prepared.json').exists():return
 path=ROOT/'Hessian134/tree.rooted.nwk';text=path.read_text();tree=Phylo.read(StringIO(text.split('\n',1)[1]),'newick')
 original=Phylo.read(ROOT/'inputs/topology134.nwk','newick');assert signature(tree)==signature(original)
 cals=read(ROOT/'design/calibrations.json');labels={}
 for c in cals:
  node=tree.common_ancestor(c['members']);assert {x.name for x in node.get_terminals()}==set(c['members']);labels[node]=c['density']
 assert tree.root in labels
 dest=ROOT/'MCMCTree/calibrated134.tre';dest.write_text('134 1\n'+bare_newick(tree,labels))
 shutil.copyfile(ROOT/'Hessian134/tree.dummy.phy',ROOT/'MCMCTree/dummy.phy')
 # PAML root-first preorder numbering is validated against its fixture output.
 node_map=[]
 for i,node in enumerate(tree.get_nonterminals(order='preorder'),135):
  node_map.append(dict(parameter=f't_n{i}',node_number=i,members=sorted(n.name for n in node.get_terminals())))
 write(ROOT/'MCMCTree/node_map.json',node_map)
 rate_beta=2/.015
 write(ROOT/'MCMCTree/settings.json',dict(time_unit_Ma=1,clock=2,clock_model='Independent lognormal branch rates',rgene_gamma=[2,rate_beta],rate_prior_mean_per_site_per_Ma=.015,rate_reference_per_generation=1.5e-8,generation_years=1,rate_is_not_fixed=True,sigma2_gamma=[2,2],BDparas=[1,1,.5],model=7,alpha=.5,ncatG=4,ndata=2,posterior_burnin=50000,posterior_sampfreq=20,posterior_nsample_per_segment=50000,prior_burnin=20000,prior_sampfreq=20,prior_nsample=10000,chains=3,root_age_fallback_omitted=True,priors_are_project_adaptations=True,calibration_family='Gamma matching mean/variance of existing BEAST lognormal densities, not identical distributions',calibrations_independent=False,native_density_product='Two factorized soft densities plus the time prior; shared-source correlation not modeled'))
 write(ROOT/'design/MCMC_input_hashes.json',{str(p):sha(p) for p in [dest,ROOT/'MCMCTree/dummy.phy',ROOT/'MCMCTree/settings.json',ROOT/'Hessian134/tree.mcmctree.hessian',ROOT/'MCMCTree/node_map.json']})
 write(ROOT/'MCMCTree/prepared.json',dict(rooted_tree_sha256=sha(path),calibrated_tree_sha256=sha(dest),ordering_preserved=True,calibration_memberships_pass=True))

def mcmc_control(c,d):
 settings=read(ROOT/'MCMCTree/settings.json');prior=c['stage']=='prior';seg=c['segment'];chain=c['chain']
 prev=ROOT/f'runs/posterior/chain{chain}/segment{seg-1:02d}/completion.json'
 checkpoint=None
 if not prior and seg>1:
  checkpoint=Path(read(prev)['checkpoint']);assert checkpoint.exists()
 if checkpoint:shutil.copyfile(checkpoint,d/'input.ckp')
 opts=dict(seed=c['seed'],seqfile=str(ROOT/'MCMCTree/dummy.phy'),treefile=str(ROOT/'MCMCTree/calibrated134.tre'),mcmcfile='mcmc.log',outfile='out.txt',ckpfile='input.ckp' if checkpoint else 'state.ckp',hessianfile=str(ROOT/'Hessian134/tree.mcmctree.hessian'),checkpoint=2 if checkpoint else 1,ndata=2,seqtype=0,usedata=0 if prior else 2,clock=2,BDparas='1 1 0.5',finetune='1: .1 .1 .1 .01 .5',print=1,rgene_gamma='2 133.333333333333',sigma2_gamma='2 2',burnin=20000 if prior else 50000 if seg==1 else 0,sampfreq=20,nsample=10000 if prior else 50000,model=7,alpha=.5,ncatG=4,cleandata=0,kappa_gamma='6 2',alpha_gamma='1 1')
 if not prior:opts['usedata']=f'2 {ROOT}/Hessian134/tree.mcmctree.hessian 0'
 (d/'mcmctree.ctl').write_text('\n'.join(f'{k} = {v}' for k,v in opts.items())+'\n');return opts

def worker(index):
 c=cases()[index-1];assert c['index']==index
 if stopped():return
 d=ROOT/'runs'/c['key'];d.mkdir(parents=True,exist_ok=True)
 with open(d/'worker.lock','a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  if complete(c).exists():return
  verify();started=time.time();attempt=int(os.environ.get('IQ2MC_ATTEMPT',0));write(d/'running.json',dict(case=c,job=os.environ.get('SLURM_JOB_ID'),attempt=attempt,start=started))
  if c['stage'] in ['ML135','Hessian134']:
   stage=c['stage'];n=135 if stage=='ML135' else 134;prefix=ROOT/stage/'tree'
   memory=int(os.environ.get('SLURM_MEM_PER_NODE','65536'));cap=max(4,int(memory/1024*.85))
   args=[IQ,'-s',ROOT/f'inputs/alignment{n}.fa','-te',ROOT/f'inputs/topology{n}.nwk','-Q',ROOT/'inputs/partitions.nex','-keep-ident','-T',os.environ.get('SLURM_CPUS_PER_TASK','32'),'-seed',c['seed'],'--prefix',prefix]
   if n==135:args+=['-o','Porch']
   else:args+=['--dating','mcmctree','--mcmc-clock','IND','--mcmc-iter','50000,20,50000','--mcmc-bds','1,1,0.5']
   write(d/f'command_attempt{attempt}.json',dict(argv=list(map(str,args)),Slurm_requested_memory_MB=memory,partitioned_model_has_no_native_mem_flag=True,case=c));run(args,BASE,d/f'application_attempt{attempt}.log')
   t=Phylo.read(str(prefix)+'.treefile','newick') if n==135 else Phylo.read(StringIO(Path(str(prefix)+'.rooted.nwk').read_text().split('\n',1)[1]),'newick')
   target=Phylo.read(ROOT/f'inputs/topology{n}.nwk','newick')
   if n==135:rooted(t,'Porch');rooted(target,'Porch')
   assert signature(t)==signature(target),'Fixed topology changed'
   result=dict(case=c,elapsed_seconds=time.time()-started,fixed_topology_verified=True,treefile=str(prefix)+'.treefile')
   if n==134:
    qa=hessian_audit(Path(str(prefix)+'.mcmctree.hessian'));write(ROOT/'results/hessian_QC.json',qa);result['hessian_QC']=qa
  elif c['stage'] in ['prior','posterior']:
   for path,h in read(ROOT/'design/MCMC_input_hashes.json').items():assert sha(path)==h,('Changed MCMC input',path)
   # An interrupted segment is replayed from the same frozen segment start/seed.
   # Completed segment checkpoints are reused for authorized longer chains.
   work=d/f'attempt{attempt:02d}';work.mkdir(exist_ok=True);opts=mcmc_control(c,work);run([MC,'mcmctree.ctl'],work,work/'console.log')
   log=work/'mcmc.log';lines=log.read_text().splitlines();header=lines[0].split();rows=[x.split() for x in lines[1:] if x.strip()]
   # The author fork writes an extra Gen=1 initial state before burn-in.
   # It is not a retained MCMC draw and is excluded from all summaries.
   if rows and int(rows[0][0])==1:rows=rows[1:]
   assert len(rows)==opts['nsample'] and all(len(x)==len(header) for x in rows)
   assert np.isfinite(np.array(rows,dtype=float)).all()
   # Capture the numbered topology for independent parameter-to-node verification.
   out=(work/'out.txt').read_text();assert 'time used' in out.lower() or (work/'FigTree.tre').exists()
   checkpoint=work/opts['ckpfile'];assert checkpoint.exists()
   result=dict(case=c,elapsed_seconds=time.time()-started,log=str(log),samples=len(rows),checkpoint=str(checkpoint),work=str(work),native_output=str(work/'out.txt'),seed=c['seed'])
  else:
   run([DPY,ROOT/'software/collect.py',ROOT,str(c['round'])],BASE,d/'application.log');result=dict(case=c,elapsed_seconds=time.time()-started)
  write(complete(c),result)

def recover():
 if not (ROOT/'design/jobs.json').exists():return
 jobs=read(ROOT/'design/jobs.json');cc=cases();latest={i:j for j in jobs for i in j['indices']}
 live=set(command(['squeue','-u','ps2327','-h','-r','-o','%i']).splitlines());ids=','.join(sorted({j['job'] for j in latest.values()}));states={}
 for line in command(['sacct','-X','-n','-P','-j',ids,'--format=JobID,State,ExitCode']).splitlines():
  a=line.split('|')
  if len(a)>=3:states[a[0]]=a
 groups={};errors=[]
 for i,j in latest.items():
  c=cc[i-1];jid=f'{j["job"]}_{i}'
  if complete(c).exists() or jid in live:continue
  a=states.get(jid)
  if not a:continue
  state=a[1].split()[0].rstrip('+')
  if state in ACTIVE:continue
  mem,hours=j['memory_GB'],j['hours']
  if state=='OUT_OF_MEMORY':mem*=2
  elif state=='TIMEOUT':hours*=2
  elif state in ['PREEMPTED','NODE_FAIL','BOOT_FAIL','REVOKED']:pass
  else:
   log=ROOT/f'logs/iq2mc_{c["stage"]}_{j["job"]}_{i}.err';msg=log.read_text()[-5000:] if log.exists() else ''
   inner=ROOT/'runs'/c['key']/(f'application_attempt{j["attempt"]}.log' if c['stage'] in ['ML135','Hessian134'] else f'attempt{j["attempt"]:02d}/console.log')
   if inner.exists():msg+='\n'+inner.read_text()[-5000:]
   if re.search(r'out of memory|cannot allocate memory|not enough memory|\boom\b',msg,re.I):mem*=2
   else:errors.append(dict(case=c['key'],job=jid,state=state,exit=a[2],message=msg[-1000:],needs_code_or_input_diagnosis=True));continue
  if mem>512 or hours>168:
   errors.append(dict(case=c['key'],state=state,message='Configured feasible resource ceiling reached'));continue
  groups.setdefault((c['stage'],mem,hours,j['attempt']+1),[]).append(i)
 for (_,mem,hours,attempt),indices in groups.items():submit(indices,mem,hours,attempt)
 write(ROOT/'results/execution_errors.json',errors)

def advance():
 cc=cases()
 if not cc:
  for stage in ['ML135','Hessian134']:ensure([dict(key=stage,stage=stage)],64,12)
  return
 h=next(x for x in cc if x['stage']=='Hessian134')
 if not complete(h).exists():return
 if not (ROOT/'design/native_handoff_fixture/completion.json').exists():
  write(ROOT/'results/handoff_validation_wait.json',dict(reason='Native partitioned IQ-TREE-to-MCMCtree handoff/soft-calibration/checkpoint fixture must pass before MCMC launch'));return
 prepare_mcmc()
 if not any(x['stage']=='prior' for x in cc):
  ensure([dict(key=f'prior/chain{i}/segment01',stage='prior',chain=i,segment=1) for i in range(1,4)],4,4)
  return
 qa=read(ROOT/'results/hessian_QC.json')
 if qa['requires_boundary_review']:
  write(ROOT/'results/approximation_attention.json',dict(reason='Material positive Hessian curvature; assess branch boundary/identifiability before posterior dating. Native ML and prior-only results retained.',QC=qa));return
 if not any(x['stage']=='posterior' for x in cc):
  ensure([dict(key=f'posterior/chain{i}/segment01',stage='posterior',chain=i,segment=1) for i in range(1,4)],4,12);return
 posterior=[x for x in cc if x['stage']=='posterior'];prior=[x for x in cc if x['stage']=='prior']
 if not all(complete(c).exists() for c in posterior+prior):return
 number=max(x['segment'] for x in posterior)
 collect=[x for x in cc if x['stage']=='collect' and x['round']==number]
 if not collect:ensure([dict(key=f'collect/round{number:02d}',stage='collect',round=number)],8,4);return
 if not complete(collect[0]).exists():return
 result=read(ROOT/'results/convergence.json')
 ml=next(x for x in cc if x['stage']=='ML135')
 if result['converged']:
  if complete(ml).exists():write(ROOT/'results/completion.json',dict(state='ML_topology_and_calibrated_ingroup_posterior_complete',convergence=result,time=time.time()))
  return
 if not (ROOT/'design/USER_STOPPED.json').exists():
  ensure([dict(key=f'posterior/chain{i}/segment{number+1:02d}',stage='posterior',chain=i,segment=number+1) for i in range(1,4)],4,12)

def tick():
 if stopped():return
 recover();advance();cc=cases();counts={}
 for c in cc:
  x=counts.setdefault(c['stage'],dict(planned=0,completed=0));x['planned']+=1;x['completed']+=int(complete(c).exists())
 write(ROOT/'results/status.json',dict(heartbeat=time.time(),monitor_job=os.environ.get('SLURM_JOB_ID'),stages=counts))
def submit_monitor():
 j=command(['sbatch','--parsable','--account=prio_coughlan','--qos=prio_coughlan','--partition=priority','--cpus-per-task=1','--mem=2G','--time=23:00:00','--job-name=iq2mc_monitor',f'--output={ROOT}/logs/monitor_%j.out','--wrap',f'exec {PY} -B {SELF} monitor']).strip().split(';')[0]
 write(ROOT/'design/monitor_submission.json',dict(job=j,time=time.time()));return j
def monitor():
 with open(ROOT/'design/monitor.lock','a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);start=time.monotonic()
  while not stopped():
   try:
    subprocess.run([str(PY),'-B',str(SELF),'tick'],check=True)
    if (ROOT/'results/completion.json').exists():return
   except Exception:
    with open(ROOT/'logs/monitor_errors.log','a') as f:f.write(time.ctime()+'\n'+traceback.format_exc()+'\n')
   if time.monotonic()-start>20*3600:break
   time.sleep(45)
 if not stopped():submit_monitor()

if __name__=='__main__':
 for d in ['inputs','design','ML135','Hessian134','MCMCTree','logs','results','runs']:(ROOT/d).mkdir(exist_ok=True)
 mode=sys.argv[1]
 if mode=='prepare':prepare()
 elif mode=='worker':worker(int(sys.argv[2]))
 elif mode=='tick':tick()
 elif mode=='monitor':monitor()
 elif mode=='launch':prepare();verify();advance();print('monitor',submit_monitor())
 else:raise ValueError(mode)
