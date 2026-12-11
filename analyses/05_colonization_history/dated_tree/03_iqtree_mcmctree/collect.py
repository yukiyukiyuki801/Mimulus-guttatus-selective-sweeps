#!/usr/bin/env python3
"""Summarize frozen author-IQ2MC outputs with independent-chain diagnostics."""
from pathlib import Path
from io import StringIO
import csv,json,sys,time
import numpy as np
import arviz as az

ROOT=Path(sys.argv[1]);ROUND=int(sys.argv[2])
def read(p):return json.loads(Path(p).read_text())
def write(p,x):
 p=Path(p);t=p.with_suffix(p.suffix+'.tmp');t.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n');t.replace(p)
def table(p,rows):
 if not rows:return
 with open(p,'w') as f:
  w=csv.DictWriter(f,list(dict.fromkeys(k for row in rows for k in row)),delimiter='\t');w.writeheader();w.writerows(rows)
def chains(stage):
 cc=[x for x in read(ROOT/'design/cases.json') if x['stage']==stage];arrays=[];headers=None;manifest=[]
 for chain in [1,2,3]:
  parts=[]
  for c in sorted([x for x in cc if x['chain']==chain],key=lambda x:x['segment']):
   result=read(ROOT/'runs'/c['key']/'completion.json');p=Path(result['log'])
   header=p.open().readline().split();a=np.loadtxt(p,skiprows=1)
   if int(a[0,0])==1:a=a[1:]
   assert len(a)==result['samples'] and np.isfinite(a).all()
   if headers is None:headers=header
   assert header==headers;parts.append(a[:,1:]);manifest.append(dict(stage=stage,chain=chain,segment=c['segment'],records=len(a),log=str(p),seed=c['seed']))
  combined=np.concatenate(parts);combined=combined[int(len(combined)*.25):];arrays.append(combined)
 n=min(len(a) for a in arrays);assert n>=1000
 return headers[1:],np.stack([a[-n:] for a in arrays]),manifest
def summary(stage):
 names,a,manifest=chains(stage);keep=np.ptp(a.reshape(-1,a.shape[-1]),axis=0)>0
 data=az.from_dict(posterior={k:a[:,:,i] for i,k in enumerate(names) if keep[i]})
 result=az.summary(data,hdi_prob=.95,round_to=None)
 result.index.name='parameter';result.to_csv(ROOT/f'results/{stage}_parameter_summary_round{ROUND}.csv')
 nonmissing=result[['ess_bulk','ess_tail','r_hat']].dropna()
 converged=bool(len(nonmissing)==len(result) and (result.ess_bulk>=200).all() and (result.ess_tail>=200).all() and (result.r_hat<=1.01).all())
 diagnostics=dict(converged=converged,post_burnin_samples_per_chain=a.shape[1],parameters_checked=len(result),minimum_ESS_bulk=float(nonmissing.ess_bulk.min()),minimum_ESS_tail=float(nonmissing.ess_tail.min()),maximum_Rhat=float(nonmissing.r_hat.max()),extra_analysis_burnin_fraction=.25,native_burnin_already_applied=True,initial_Gen1_state_excluded=True)
 return names,a,manifest,diagnostics

post_names,post,post_manifest,diagnostics=summary('posterior')
prior_names,prior,prior_manifest,prior_diagnostics=summary('prior')
lookup={name:i for i,name in enumerate(post_names)};prior_lookup={name:i for i,name in enumerate(prior_names)}
nodes=read(ROOT/'MCMCTree/node_map.json');node_rows=[]
for node in nodes:
 key=node['parameter'];assert key in lookup
 x=post[:,:,lookup[key]].ravel();lo,med,hi=np.quantile(x,[.025,.5,.975])
 node_rows.append(dict(parameter=key,node_number=node['node_number'],n_descendants=len(node['members']),posterior_mean_Ma=float(x.mean()),posterior_median_Ma=float(med),equal_tail_025_Ma=float(lo),equal_tail_975_Ma=float(hi),posterior_mean_years=float(x.mean()*1e6),posterior_median_years=float(med*1e6),equal_tail_025_years=float(lo*1e6),equal_tail_975_years=float(hi*1e6),members=','.join(node['members'])))
table(ROOT/'results/all_node_ages.tsv',node_rows)
byparam={x['parameter']:x for x in node_rows};groups=read(ROOT/'design/report_groups.json');named=[]
for name,members in groups.items():
 if len(members)<2:continue
 group=set(members);node=min((x for x in nodes if group<=set(x['members'])),key=lambda x:len(x['members']))
 named.append(dict(group=name,sampled_members=len(group),monophyletic=set(node['members'])==group,**byparam[node['parameter']]))
table(ROOT/'results/named_node_ages.tsv',named)
calibrations=[]
for c in read(ROOT/'design/calibrations.json'):
 node=next(x for x in nodes if set(x['members'])==set(c['members']));key=node['parameter'];x=prior[:,:,prior_lookup[key]].ravel();lo,med,hi=np.quantile(x,[.025,.5,.975])
 calibrations.append(dict(calibration=c['id'],parameter=key,published_point_Ma=c['published_point_Ma'],density=c['density'],prior_only_median_Ma=float(med),prior_only_025_Ma=float(lo),prior_only_975_Ma=float(hi),posterior_median_Ma=byparam[key]['posterior_median_Ma'],posterior_025_Ma=byparam[key]['equal_tail_025_Ma'],posterior_975_Ma=byparam[key]['equal_tail_975_Ma']))
table(ROOT/'results/calibration_prior_posterior.tsv',calibrations)
table(ROOT/'results/chain_segment_provenance.tsv',post_manifest+prior_manifest)
diagnostics.update(round=ROUND,prior_only_diagnostics=prior_diagnostics,requirements='Three chains; additional25percent burn-in; all nonconstant traced parameters ESSbulk/tail>=200 and rank-normalized split Rhat<=1.01',updated=time.time())
write(ROOT/'results/convergence.json',diagnostics)
write(ROOT/f'results/convergence_round{ROUND}.json',diagnostics)

# Preserve topology and annotate all posterior median node ages, in Ma.
from Bio import Phylo
text=(ROOT/'MCMCTree/calibrated134.tre').read_text().split('\n',1)[1]
t=Phylo.read(StringIO(text),'newick');mapping={}
for number,node in enumerate(t.get_nonterminals(order='preorder'),135):
 r=byparam[f't_n{number}'];assert {x.name for x in node.get_terminals()}==set(r['members'].split(','));mapping[node]=r
def render(node,parent=None):
 if node.is_terminal():body=node.name;height=0
 else:
  r=mapping[node];height=r['posterior_median_Ma'];body='('+','.join(render(c,height) for c in node.clades)+')';body+=f'[&age_Ma={height:.10g},age95_Ma={{{r["equal_tail_025_Ma"]:.10g},{r["equal_tail_975_Ma"]:.10g}}}]'
 if parent is not None:
  length=parent-height;assert length>=-1e-10;body+=':'+format(max(0,length),'.12g')
 return body
(ROOT/'results/ingroup134_posterior_median_Ma.nwk').write_text(render(t.root)+';\n')
lines=['# Calibrated 500-gene IQ2MC results','',f'Round{ROUND}; convergence passed: **{diagnostics["converged"]}**.','',f'Post-burn-in draws/chain: {diagnostics["post_burnin_samples_per_chain"]}; minimum bulk ESS: {diagnostics["minimum_ESS_bulk"]}; maximum Rhat: {diagnostics["maximum_Rhat"]}.','', '|Group|Median age(years)|95%equal-tail interval(years)|Monophyletic|','|---|---:|---:|---|']
for r in named:
 if r['group'] in ['guttatus','northern','coastal','southern']:lines.append(f'|{r["group"]}|{r["posterior_median_years"]:,.0f}|{r["equal_tail_025_years"]:,.0f}–{r["equal_tail_975_years"]:,.0f}|{r["monophyletic"]}|')
lines+=['','These are concatenated gene-sequence MRCA ages, not MSC or demographic population-split estimates. Porch was used for ML rooting and is outside this134-tip dated ingroup. Two secondary, shared-source rate-based calibration estimates are represented by broadened soft Gamma densities matched to the previous BEAST densities in mean and variance. These are not the same density families as BEAST lognormals, nor independent fossil calibrations.','', 'Posterior median tree, complete node/membership tables, independent-chain diagnostics, prior-only distributions and segment/source provenance accompany this report. Interpret nonconverged results only as provisional. Existing BEAST results are unchanged.']
(ROOT/'results/RESULTS.md').write_text('\n'.join(lines)+'\n')
# Existing project documentation receives a pointer, not a second methods narrative.
marker='<!-- IQ2MC_GENE_RESULTS_20261107 -->'
base=ROOT.parents[1]
for name in ['20_current_chapter_results_summary.md','21_progress_report_analysis_inventory.md']:
 p=base/name;s=p.read_text()
 if marker not in s:p.write_text(marker+'\n\nThe new 500-gene IQ-TREE/MCMCtree comparison now has [node-age tables and diagnostics](phylogeny_dating/iqtree_genes_calibrated_20261107/results/RESULTS.md). Read convergence status before interpreting dates; existing BEAST jobs and outputs remain separate.\n\n'+s)
