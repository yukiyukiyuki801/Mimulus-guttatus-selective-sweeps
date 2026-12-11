from pathlib import Path
import json,os,sys,subprocess,math,time,traceback
import numpy as np
R=Path(__file__).resolve().parent.parent;B=R.parent.parent;PY=B/'tools/slim_origin_env/bin/python';SLIM=B/'tools/slim_origin_env/bin/slim'
def atomic(p,v):
 t=p.with_suffix('.tmp');t.write_text(json.dumps(v,indent=2));t.replace(p)
def allocate_deme_sizes(total,cfg):
 k=len(cfg['sampling']);ss=[total//k+int(j<total%k) for j in range(k)]
 if cfg.get('sample_aware_deme_rounding',False):
  needed=[max(1,x['n_samples']) for x in cfg['sampling']]
  assert total>=sum(needed),('Insufficient total census for original sample',total,sum(needed))
  for j in range(k):
   while ss[j]<needed[j]:
    donor=max((i for i in range(k) if ss[i]>needed[i]),key=lambda i:(ss[i]-total/k,ss[i]-needed[i],-i))
    ss[donor]-=1;ss[j]+=1
  assert all(ss[j]>=needed[j] for j in range(k))
 assert sum(ss)==total and min(ss)>0
 return ss
def prepare(c,out,cfg_override=None):
 cfg=json.loads((R/'design/configs.json').read_text())[c['variant']] if cfg_override is None else json.loads(json.dumps(cfg_override));assert cfg['feasible'];# structure x selfing fit (18 Nov 2026): user explicitly authorized overriding the zero-selfing rule here.
 F=cfg['selfing']/(2-cfg['selfing']);cfg['selfing_effective_Ne_correction']=1+F;Q=cfg['Q'];rng=np.random.default_rng(c['seed']);rp=cfg['contract']['background']['rate_prior'];m=rp['mean_parameter'];cap=m*rp['upper_multiple'];r=-m*math.log(1-rng.uniform()*(1-math.exp(-cap/m)));mu=float(rng.uniform(*cfg['contract']['mutation_rate_uniform']))
 E=cfg['history']['backward_epochs'];structure_age=cfg['structure_onset_generations'];oldest=max(structure_age,E[-1]['age_generations'],cfg.get('simulation_start_generations',0));end=2+round(oldest/Q);struct=end-round(structure_age/Q);cfg['end_tick']=end
 def ne(age):return next(e['Ne'] for e in reversed(E) if age>=e['age_generations'])
 def sizes(N):
  total=round(N*cfg['selfing_effective_Ne_correction']/Q);return allocate_deme_sizes(total,cfg)
 initial=sizes(ne(max(0,structure_age-1e-6)));defs=dict(R=r*Q,NROOT=round(cfg['root_scaled']*cfg['selfing_effective_Ne_correction']),INIT_SIZES='c('+','.join(map(str,initial))+')',END_TICK=end,STRUCT_TICK=struct,DEMOGRAPHY_FILE=json.dumps(str(out/'demography.eidos')),OUT=json.dumps(str(out)))
 text='''function (void) applyMating(void) {\n pops=sim.subpopulations[sim.subpopulations.id>=100];\n for (recipient in pops) {\n  sources=pops[pops.id!=recipient.id];\n  if (size(sources)>0) recipient.setMigrationRates(sources,rep(WITHIN/size(sources),size(sources)));\n  recipient.setSelfingRate(SELFING);\n }\n}\nfunction (void) demographicChanges(void) {\n'''
 for j in reversed(range(1,len(E))):
  tick=end-round(E[j]['age_generations']/Q);N=E[j-1]['Ne'];ss=sizes(N)
  # A size change coinciding with structure formation is enacted by the split size directly.
  if tick==struct:continue
  text+=f' if (sim.cycle=={tick}) {{ if (sim.cycle<STRUCT_TICK) p1.setSubpopulationSize(asInteger({round(N*cfg['selfing_effective_Ne_correction']/Q)})); else {{ sizes=c('+','.join(map(str,ss))+');pops=sim.subpopulations[sim.subpopulations.id>=100];for (j in seqAlong(pops)) pops[j].setSubpopulationSize(asInteger(sizes[j]));applyMating(); } }\n'
 text+='}\n';(out/'demography.eidos').write_text(text)
 defs.update(WITHIN=cfg['within_M']/(2*np.mean(cfg['scaled_sizes_present_to_oldest'][0])/cfg['selfing_effective_Ne_correction']),SELFING=cfg['selfing']);assert 0<=defs['WITHIN']<1
 return cfg,defs,r,mu

def run(index):
 c=json.loads((R/'design/cases.json').read_text())[index];out=R/'runs'/f'case_{index:05d}';out.mkdir(parents=True,exist_ok=True)
 if (out/'status.json').exists() and json.loads((out/'status.json').read_text()).get('state')=='complete':return
 cfg,defs,r,mu=prepare(c,out);atomic(out/'parameters.json',dict(case=c,scaled=defs,mu=mu,r=r,config=cfg));atomic(out/'status.json',dict(state='forward',time=time.time()))
 if not (out/'neutral.trees').exists():
  cmd=[str(SLIM),'-s',str(c['seed'])]
  for k,v in defs.items():cmd+=['-d',f'{k}={v}']
  with (out/'forward.log').open('w') as f:subprocess.run(cmd+[str(R/'software/neutral.slim')],stdout=f,stderr=subprocess.STDOUT,check=True)
 atomic(out/'status.json',dict(state='ancestry_completion',time=time.time()))
 import tskit,pyslim,msprime
 if not (out/'genotypes_full.npz').exists():
  ts=tskit.load(out/'neutral.trees');alive=pyslim.individuals_alive_at(ts,0);nodes=[None]*len(cfg['sample_names']);rng=np.random.default_rng(c['seed']+31)
  for j,s in enumerate(cfg['sampling']):
   available=[int(i) for i in alive if ts.individual(int(i)).metadata['subpopulation']==100+j]
   for idx,i in zip(s['sample_indices'],rng.choice(available,s['n_samples'],replace=False)):nodes[idx]=list(ts.individual(int(i)).nodes)
  assert all(x is not None for x in nodes);ts=ts.simplify([v for x in nodes for v in x],keep_input_roots=True)
  ts=pyslim.recapitate(ts,ancestral_Ne=cfg['root_scaled'],recombination_rate=defs['R'],random_seed=c['seed']+1,model=msprime.StandardCoalescent());assert all(t.num_roots==1 for t in ts.trees())
  tables=ts.dump_tables();tables.nodes.time*=cfg['Q'];ts=tables.tree_sequence();ts=msprime.sim_mutations(ts,rate=mu,model=msprime.BinaryMutationModel(),random_seed=c['seed']+2,keep=False)
  # Native variants are mapped to discrete bases once, keeping the first unique coordinate.
  pos=np.asarray(ts.tables.sites.position,dtype=np.int64);G=ts.genotype_matrix().astype(np.int8);_,ii=np.unique(pos,return_index=True);ii=np.sort(ii);pos,G=pos[ii],G[ii];gt=G.reshape(len(G),len(cfg['sample_names']),2)
  np.savez_compressed(out/'genotypes_full.npz',positions=pos,genotypes=gt)
 atomic(out/'status.json',dict(state='phasing_and_metrics',time=time.time()))
 from observe import simulated  # observation pipeline (masks, missingness, Beagle) unchanged
 simulated(c,cfg,out)
 atomic(out/'status.json',dict(state='complete',time=time.time(),seed=c['seed'],Q=cfg['Q'],group=c['group'],variant=c['variant'],mu=mu,r=r,paired_model=False))
if __name__=='__main__':
 try:run(int(sys.argv[1]))
 except Exception as e:
  out=R/'runs'/f'case_{int(sys.argv[1]):05d}';out.mkdir(parents=True,exist_ok=True);atomic(out/'status.json',dict(state='technical_error',error=repr(e),traceback=traceback.format_exc()));raise
