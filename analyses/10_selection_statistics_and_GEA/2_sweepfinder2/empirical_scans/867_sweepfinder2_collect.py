#!/usr/bin/env python3
"""Conditional neutral calibration and paired derived/ancestral signal comparison."""
from pathlib import Path
import os,json,csv,collections,sys,subprocess,fcntl,gzip
import numpy as np
from scipy.stats import norm
BASE=Path(os.environ.get('CH4_BASE',Path.cwd())).resolve();ROOT=BASE/'selection_scans/sweepfinder2_six_groups_20261026'
def read(p):return list(csv.DictReader(p.open(),delimiter='\t'))
def write(p,v):p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_name(p.name+'.tmp');tmp.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n');tmp.replace(p)
def table(p,rr):
 if not rr:return
 with p.open('w') as f:w=csv.DictWriter(f,fieldnames=list(rr[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rr)
def wilson(k,n):
 if not n:return None,None
 z=norm.ppf(.975);p=k/n;den=1+z*z/n;center=(p+z*z/(2*n))/den;half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den;return float(center-half),float(center+half)
def main():
 c=json.loads((ROOT/'design/config.json').read_text());emp=[]
 cases=json.loads((ROOT/'design/scan_cases.json').read_text())
 for r in cases:
  p=ROOT/'scans'/f"case_{r['case_id']:04d}";assert (p/'completion.json').exists();rr={}
  for line in (p/'window_scores.jsonl').read_text().splitlines():
   v=json.loads(line);rr[v['window_index']]=v
  assert set(rr)==set(r['windows']);emp.extend(rr.values())
 assert len({(r['group_id'],r['chrom'],r['start0']) for r in emp})==len(emp)
 null=[]
 for row in json.loads((ROOT/'design/neutral_cases.json').read_text()):
  p=ROOT/'neutral'/f"case_{row['case_id']:04d}";assert (p/'completion.json').exists();null+=json.loads((p/'scores.json').read_text())
 table(ROOT/'results/neutral_family_scores.tsv',null);thresholds=[];comparison=[];labelled=[];bootrows=[];seed=np.random.default_rng(2026102867)
 # Annotate all window peaks,not only peaks selected after threshold inspection.
 gene_path=Path('/gpfs/gibbs/project/coughlan/shared/genomes/ref/annotations/Mguttatusvar_IM62_797_v3.1.gene.gff3.gz');genes={}
 if gene_path.exists():
  with gzip.open(gene_path,'rt') as f:
   for line in f:
    if line.startswith('#'):continue
    z=line.rstrip().split('\t')
    if len(z)!=9 or z[2]!='gene':continue
    attrs=dict(a.split('=',1) for a in z[8].split(';') if '=' in a);genes.setdefault(z[0],[]).append((int(z[3]),int(z[4]),attrs.get('Name',attrs.get('ID',''))))
 for r in emp:
  gg=genes.get(r['chrom'],[])
  if gg:
   a=np.array([g[0] for g in gg]);b=np.array([g[1] for g in gg]);distance=np.maximum(np.maximum(a-r['peak_position1'],r['peak_position1']-b),0);nearest=np.flatnonzero(distance==distance.min());r.update(nearest_peak_genes=';'.join(gg[i][2] for i in nearest),nearest_gene_distance_bp=int(distance.min()),genes_overlapping_50kb=';'.join(g[2] for g in gg if g[0]<=r['end0'] and g[1]>r['start0']))
  else:r.update(nearest_peak_genes='annotation_unavailable',nearest_gene_distance_bp=None,genes_overlapping_50kb='annotation_unavailable')
 for pair in ['coast','north','south']:
  nn=[r for r in null if r['pair']==pair and r['paired_eligible']];fam={}
  for r in nn:fam.setdefault(r['family_id'],{})[r['target']]=r
  tr=[v for v in fam.values() if v['anc']['role']=='train'];va=[v for v in fam.values() if v['anc']['role']=='validation'];assert len(tr)>=100 and len(va)>=20,(pair,len(tr),len(va));train=np.array([[v[t]['max_CLR'] for t in ['anc','der']] for v in tr],float)
  ee=[r for r in emp if r['pair']==pair];windows={}
  for r in ee:windows.setdefault((r['chrom'],r['start0']),{})[r['target']]=r
  assert all(set(v)=={'anc','der'} for v in windows.values());keys=sorted(windows);score=np.array([[windows[k][t]['max_CLR'] for t in ['anc','der']] for k in keys]);blocks=np.array([f'{chrom}:{a//1000000}' for chrom,a in keys]);ub=sorted(set(blocks));bi=[np.flatnonzero(blocks==b) for b in ub];bychr={chrom:[j for j,b in enumerate(ub) if b.split(':')[0]==chrom] for chrom in c['chromosomes']};bychr={k:v for k,v in bychr.items() if v};N=len(keys)
  # Keep all original-window labels for overlap;their absence is not neutrality.
  with (BASE/'selection_scans/slim_fourfold_observations_20261025/design/windows.tsv').open() as f:orig=[r for r in csv.DictReader(f,delimiter='\t') if r['broad_clade']==pair]
  ann={(r['target_population'],r['chrom'],int(r['start0'])):r for r in orig}
  for alpha in c['nominal_neutral_FPR']:
   cut=np.quantile(train,1-alpha,axis=0,method='higher');binary=score>cut;point=binary.mean(0);diff=float(point[1]-point[0]);ratio=float(point[1]/point[0]) if point[0]>0 else None
   for j,target in enumerate(['anc','der']):
    held=np.array([v[target]['max_CLR'] for v in va]);k=int((held>cut[j]).sum());lo,hi=wilson(k,len(held));thresholds.append(dict(pair=pair,target=target,nominal_FPR=alpha,CLR_threshold=float(cut[j]),calibration_families=len(train),training_exceedances=int((train[:,j]>cut[j]).sum()),heldout_families=len(held),heldout_exceedances=k,heldout_FPR=k/len(held),heldout_FPR_CI025=lo,heldout_FPR_CI975=hi,quantile='higher;strict_score_gt_threshold',conditional_null=True))
   boot=[]
   for iteration in range(2000):
    resampled=train[seed.integers(len(train),size=len(train))];q=np.quantile(resampled,1-alpha,axis=0,method='higher');calls=score>q;blocksum=np.array([calls[ii].sum(0) for ii in bi]);blockn=np.array([len(ii) for ii in bi]);draw=np.concatenate([seed.choice(ids,len(ids),replace=True) for ids in bychr.values()]);rate=blocksum[draw].sum(0)/blockn[draw].sum();boot.append([float(rate[0]),float(rate[1]),float(rate[1]-rate[0]),float(rate[1]/rate[0]) if rate[0]>0 else np.nan])
   boot=np.array(boot);interval=np.quantile(boot[:,:3],[.025,.975],axis=0);ratio_ci=np.quantile(boot[:,3],[.025,.975]) if np.isfinite(boot[:,3]).all() else [None,None];simultaneous=np.quantile(boot[:,2],[.05/(2*3),1-.05/(2*3)])
   comparison.append(dict(pair=pair,nominal_FPR=alpha,paired_eligible_windows=N,genomic_blocks=len(ub),anc_signal_windows=int(binary[:,0].sum()),der_signal_windows=int(binary[:,1].sum()),anc_fraction=float(point[0]),der_fraction=float(point[1]),anc_fraction_CI025=float(interval[0,0]),anc_fraction_CI975=float(interval[1,0]),der_fraction_CI025=float(interval[0,1]),der_fraction_CI975=float(interval[1,1]),derived_minus_ancestral=diff,difference_CI025=float(interval[0,2]),difference_CI975=float(interval[1,2]),derived_over_ancestral=ratio,ratio_CI025=None if ratio_ci[0] is None else float(ratio_ci[0]),ratio_CI975=None if ratio_ci[1] is None else float(ratio_ci[1]),CI_excludes_zero=bool(interval[0,2]>0 or interval[1,2]<0),difference_Bonferroni3_CI025=float(simultaneous[0]),difference_Bonferroni3_CI975=float(simultaneous[1]),Bonferroni3_CI_excludes_zero=bool(simultaneous[0]>0 or simultaneous[1]<0),ratio_bootstrap_undefined=int(np.sum(~np.isfinite(boot[:,3]))),interval_scope='Exploratory paired1Mb genomic blocks+paired null-training-family resampling;not genome-wideFDR or independent model validation'))
   for b,vals in enumerate(boot):bootrows.append(dict(pair=pair,nominal_FPR=alpha,iteration=b,anc_fraction=float(vals[0]),der_fraction=float(vals[1]),difference=float(vals[2]),ratio=float(vals[3]) if np.isfinite(vals[3]) else None))
   for i,k in enumerate(keys):
    for j,target in enumerate(['anc','der']):
     rec=dict(windows[k][target]);original=ann.get((target,k[0],k[1]));rec.update(top_isafe_position1=None,top_isafe_score=None,window_ABC_preference='pending_or_unavailable',window_ABC_winning_support=None)
     if original:
      origin=BASE/'selection_scans/slim_north_candidate_alleles_20261026/isafe_abcrf' if pair=='north' else BASE/'selection_scans/slim_coast_south_extension_20261026'/pair/'isafe_abcrf';fp=origin/'empirical_features'/f"task_{int(original['task_id']):05d}"/'features.json'
      if fp.exists():
       lead=json.loads(fp.read_text())['candidates']['default']
       if lead:rec.update(top_isafe_position1=int(original['region_start0'])+int(lead[0]['local_position'])+1,top_isafe_score=float(lead[0]['score']))
      pref=(origin/'empirical_sensitivity/default_top1' if pair=='north' else origin/'empirical')/f'{target}_three_preferences.tsv'
      if pref.exists():
       matched=[a for a in read(pref) if int(a['window_id'])==int(original['task_id'])]
       if matched:rec.update(window_ABC_preference=matched[0]['preferred_model'],window_ABC_winning_support=float(matched[0]['ABC_RF_winning_support']))
     rec.update(nominal_FPR=alpha,CLR_threshold=float(cut[j]),hard_sweep_like_signal=bool(binary[i,j]),original_diploshic_window_id=original['task_id'] if original else '',original_diploshic_class=original['diploshic_class'] if original else '',interpretation='Conditional hard-sweep-like signal;not verified hard sweep or de novo origin');labelled.append(rec)
 table(ROOT/'results/neutral_thresholds_and_heldout_FPR.tsv',thresholds);table(ROOT/'results/derived_ancestral_comparison.tsv',comparison);table(ROOT/'results/calibrated_window_scores.tsv',labelled);table(ROOT/'results/paired_block_bootstrap.tsv',bootrows)
 # Preserve denominator/exclusion tables for each pair and chromosome.
 eligibility=[]
 for pair in ['coast','north','south']:
  for chrom in c['chromosomes']:
   p=ROOT/'inputs'/chrom;qc=read(p/'window_qc.tsv');good=set(json.loads((p/(pair+'.paired_eligible_windows.json')).read_text()));eligibility.append(dict(pair=pair,chrom=chrom,total_windows=len(qc),paired_eligible=len(good),excluded=len(qc)-len(good),criteria='full50kb,full550kbcontext,>=10kbunmasked,>=5unmasked2kbgridpoints,>=20SNPsineachgroup'))
 table(ROOT/'results/window_eligibility.tsv',eligibility)
 # Descriptive raw score ranks are kept apart from calibrated binary signals.
 rankrows=[]
 for group in sorted({r['group_id'] for r in emp}):
  rr=sorted([r for r in emp if r['group_id']==group],key=lambda r:r['max_CLR']);vals=np.array([r['max_CLR'] for r in rr]);q=float(np.quantile(vals,.99))
  for r in rr:rankrows.append(dict(r,empirical_percentile=float(np.searchsorted(vals,r['max_CLR'],'right')/len(vals)),exploratory_top1pct=bool(r['max_CLR']>q),not_formal_significance=True))
 table(ROOT/'results/empirical_scores_and_ranks.tsv',rankrows)
 marker='<!-- SWEEPFINDER2_PAIRED_CALIBRATED_RESULTS_20261026 -->';text='\n'+marker+'\n## Completed six-group conditional sweep-signal comparison\n\nUsed own-group folded spectra,no recombination map,2kb grid and matched550kb inference contexts around eligible50kb windows. Neutral thresholds were calibrated only on training families;held-out exceedances and Wilson intervals remain explicit in`results/neutral_thresholds_and_heldout_FPR.tsv`. Equal nominal false-positive rates do not guarantee identical true calibration or detection power across groups. Reference demography/Q100/site-observation approximations remain conditional.\n\n| Pair | Nominal neutral FPR | Eligible paired windows | Anc fraction | Der fraction | Der−anc95%interval |\n| --- | --- | --- | --- | --- | --- |\n'
 for r in comparison:text+=f"| {r['pair']} | {r['nominal_FPR']} | {r['paired_eligible_windows']} | {r['anc_fraction']:.5f} | {r['der_fraction']:.5f} | {r['difference_CI025']:.5f}–{r['difference_CI975']:.5f} |\n"
 text+='\nApproximate Bonferroni-adjusted bootstrap difference intervals for the three pairwise primary comparisons are also retained;the secondary5%threshold is an explicitly separate sensitivity analysis. Ratio intervals are left unavailable if any bootstrap ancestral denominator is zero,rather than discarding those replicates.\n\nOutputs:`selection_scans/sweepfinder2_six_groups_20261026/results/`. These are hard-sweep-like signals under a specified null calibration,not true hard-sweep counts or proof of mutational origin.1Mb-block and null-family bootstrap intervals reflect the implemented empirical dependence/null-sampling scheme;they omit uncertainty in demographic-model estimation and quality/polarization/site-model misspecification. Comparisons across the three pairs and two thresholds are exploratory;no genome-wide or cross-pairFDR guarantee is made.\n'
 with (ROOT/'design/md.lock').open('a') as f:
  fcntl.flock(f,fcntl.LOCK_EX);p=BASE/'39_SweepFinder2_six_group_scan_plan.md';s=p.read_text()
  if marker not in s:p.write_text(s+text)
 write(ROOT/'results/statistical_completion.json',dict(state='complete',empirical_windows=len(emp),neutral_histories=len(null)//2,comparison= comparison))
 plot(comparison)
 subprocess.run([sys.executable,'-I','-B',str(ROOT/'software/868_sweepfinder2_position_comparison.py')],check=True)
 write(ROOT/'results/completion.json',dict(state='complete',groups=6,comparison= comparison,primary_nominal_FPR=.01,secondary_nominal_FPR=.05,primary_unit='2kbtestpositions',primary_comparison_file='position_based_derived_ancestral_comparison.tsv',fixed50kb_summaries='secondary',formal_genomewide_FDR=False,scope='Conditional hard-sweep-like signal fractions;not true sweep prevalence',figure_QA='See figures/qa_status.json;manual inspection before publication'))
 print(json.dumps(comparison,indent=2))

def plot(comparison):
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 from matplotlib.lines import Line2D
 SKILL=Path('/path/to/figure_qa_helpers');sys.path.insert(0,str(SKILL/'scripts'));from audit_panel_alignment import require_matplotlib_panel_alignment
 plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['DejaVu Sans'],'font.size':7,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False});fig,ax=plt.subplots(1,2,figsize=(7.2,3.8));fig.subplots_adjust(left=.09,right=.97,bottom=.28,top=.84,wspace=.42);pairs=['coast','north','south']
 rr=[next(r for r in comparison if r['pair']==p and r['nominal_FPR']==.01) for p in pairs];x=np.arange(3)
 for target,offset,color in [('anc',-.09,'#657c91'),('der',.09,'#c56d3d')]:
  y=np.array([r[target+'_fraction'] for r in rr])*100;lo=np.array([r[target+'_fraction_CI025'] for r in rr])*100;hi=np.array([r[target+'_fraction_CI975'] for r in rr])*100
  # Percentile intervals can fall wholly on one side of the point estimate when the bootstrap is biased.
  # Draw intervals directly rather than clipping errors to force centering.
  ax[0].vlines(x+offset,lo,hi,color=color,lw=1.2);ax[0].plot(x+offset,y,'o',color=color,ms=4,label='Ancestral' if target=='anc' else 'Derived')
 ax[0].set_ylabel('Hard-sweep-like windows (%)');ax[0].set_xticks(x,pairs);fig.legend(*ax[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.12),ncol=2,fontsize=6.5);ax[0].set_title('Matched neutral false-positive target: 1%',fontsize=8)
 d=np.array([r['derived_minus_ancestral'] for r in rr])*100;lo=np.array([r['difference_CI025'] for r in rr])*100;hi=np.array([r['difference_CI975'] for r in rr])*100;ax[1].axhline(0,color='#999999',lw=.7,ls='--');ax[1].vlines(x,lo,hi,color='#444444',lw=1.2);ax[1].plot(x,d,'o',color='#444444',ms=4);ax[1].set_xticks(x,pairs);ax[1].set_ylabel('Derived − ancestral (percentage points)');ax[1].set_title('Paired genomic-block comparison',fontsize=8)
 for i,a in enumerate(ax):a.text(-.15,1.06,'ab'[i],transform=a.transAxes,fontweight='bold',fontsize=9,ha='left',va='bottom');a.tick_params(labelsize=6)
 fig.text(.5,.025,'95% intervals: paired 1-Mb genomic-block and neutral-family bootstrap. Conditional simulation calibration; not true sweep prevalence.',ha='center',fontsize=5.6)
 dest=ROOT/'figures/derived_ancestral_calibrated_signals';fig.canvas.draw();require_matplotlib_panel_alignment(fig,json_out=str(dest)+'.alignment.json',overlay_svg=str(dest)+'.alignment.svg',tolerance_pt=1.5,gutter_tolerance_pt=1.5,strict=True);fig.savefig(str(dest)+'.pdf');fig.savefig(str(dest)+'.svg');fig.savefig(str(dest)+'.png',dpi=300);fig.savefig(str(dest)+'.tiff',dpi=600);plt.close(fig)
 table(ROOT/'figures/derived_ancestral_calibrated_signals_source.tsv',rr);qa=[]
 for name,args in [('source',['validate_figure.py',str(Path(__file__).resolve())]),('text',['audit_pdf_text.py',str(dest)+'.pdf']),('collisions',['audit_figure_collisions.py',str(dest)+'.pdf','--json-out',str(dest)+'.collision-audit.json','--overlay-pdf',str(dest)+'.collision-audit.pdf'])]:
  p=subprocess.run([sys.executable,str(SKILL/'scripts'/args[0])]+args[1:],text=True,capture_output=True);(ROOT/'figures'/f'{name}_qa.log').write_text(p.stdout+p.stderr);qa.append(dict(check=name,returncode=p.returncode))
 write(ROOT/'figures/qa_status.json',dict(automated=qa,manual_visual_review_pending=True,publication_ready=False));write(ROOT/'figures/figure_contract.json',dict(question='Do derived groups show more simulation-calibrated hard-sweep-like signals than their paired ancestral groups?',claim='Report observed paired differences and uncertainty without assuming a positive effect',archetype='quantitative grid',panels='a calibrated fractions;b paired differences',center='Window fractions on common eligible regions',interval='Paired1Mb genomic block+neutral-family bootstrap95%',backend='Python',source_data='derived_ancestral_calibrated_signals_source.tsv',null_scope='Fixed accepted demographic models and observation approximations'))
if __name__=='__main__':main()
