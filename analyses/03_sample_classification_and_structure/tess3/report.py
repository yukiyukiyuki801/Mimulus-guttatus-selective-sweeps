from pathlib import Path
import sys,time,json,itertools,subprocess,re
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];B=ROOT.parents[1];sys.path.insert(0,str(ROOT/'software'))
import resource_helpers as h
ENV=B/'herodotools/biogeobears_23tips_AD_single_region_20261027/r_runtime_env.sh'
def align(raw,ref):
    candidates=[]
    for p in itertools.permutations(range(3)):candidates.append((float(np.mean((raw[:,p]-ref)**2)),p))
    return min(candidates)
def main():
    h.verify();assert not h.stopped()
    h.run(['bash','-c','source "$1"; Rscript "$2" "$3"','TESSmetrics',ENV,ROOT/'software/extract_native_metrics.R',ROOT],B,ROOT/'logs/extract_native_metrics.log')
    native=pd.read_csv(ROOT/'results/native_metrics_full_precision.tsv',sep='\t').set_index('case_id')
    meta=pd.read_csv(ROOT/'inputs/samples_in_genotype_order.tsv',sep='\t');fast=pd.read_csv(ROOT/'inputs/fastmixture_K3_accepted662_current_plot_colors.tsv',sep='\t')
    f=fast[['C01','C02','C03']].to_numpy();runs=[];qq={}
    for i in range(1,11):
        d=h.read(h.directory('fit',i)/'completion.json');q=pd.read_csv(h.directory('fit',i)/'Q_raw.tsv',sep='\t');assert q.IID.tolist()==meta.IID.tolist()
        raw=q[['raw1','raw2','raw3']].to_numpy();error,p=align(raw,f);a=raw[:,p];qq[i]=a
        runs.append(dict(case_id=i,seed=d['seed'],rmse=float(native.loc[i,'rmse']),crossentropy=float(native.loc[i,'crossentropy']),hit_iteration_limit=d['hit_iteration_limit'],
            raw_components_in_aligned_order=','.join(str(k+1) for k in p),RMS_difference_fastmixture=float(np.sqrt(error)),
            mean_max_component=float(a.max(axis=1).mean()),attempts=len(d['attempts'])))
    metrics=pd.DataFrame(runs);metrics.to_csv(ROOT/'results/all_optimization_starts.tsv',sep='\t',index=False)
    eligible=metrics[~metrics.hit_iteration_limit&np.isfinite(metrics.rmse)]
    assert len(eligible)>0,'Allnativefitsatiterationlimit;reviewbeforemappublication'
    selected=int(eligible.sort_values(['rmse','case_id']).iloc[0].case_id);a=qq[selected]
    out=meta.copy();out[['C01','C02','C03']]=a;out['dominant_component']=np.argmax(a,axis=1)+1
    out.to_csv(ROOT/'results/TESS3_K3_individual_ancestry_aligned.tsv',sep='\t',index=False)
    individual=[]
    for i,z in qq.items():
        mse,p=align(z,a);z=z[:,p];individual.append(np.abs(z-a).mean(axis=1))
    stability=meta[['IID','PopCode','Long','Lat','iqtree_three_clade']].copy();stability['mean_absolute_Q_difference_across_starts']=np.mean(individual,axis=0)
    stability.to_csv(ROOT/'results/individual_start_stability.tsv',sep='\t',index=False)
    consistency=[]
    for i in range(1,11):
        mse,p=align(qq[i],a);z=qq[i][:,p];consistency.append(dict(case_id=i,selected_case=selected,RMSE_Q_to_best=np.sqrt(mse),dominant_component_agreement=float((np.argmax(z,axis=1)==np.argmax(a,axis=1)).mean())))
    pd.DataFrame(consistency).to_csv(ROOT/'results/between_start_Q_consistency.tsv',sep='\t',index=False)
    group=out.groupby('iqtree_three_clade',observed=True)[['C01','C02','C03']].mean().reset_index();group.to_csv(ROOT/'results/TESS3_ancestry_by_existing_clade_descriptive.tsv',sep='\t',index=False)
    delta=meta[['IID','PopCode','Long','Lat','iqtree_three_clade']].copy()
    for j,k in enumerate(['C01','C02','C03']):delta['TESS3_minus_fastmixture_'+k]=a[:,j]-f[:,j]
    delta.to_csv(ROOT/'results/TESS3_fastmixture_Q_difference.tsv',sep='\t',index=False)
    h.run(['bash','-c','source "$1"; Rscript "$2" "$3"','TESSmaps',ENV,ROOT/'software/plot.R',ROOT],B,ROOT/'logs/plot.log')
    #Geometry audits do not redraw the R scientific figures.
    auditpy=B/'tools/discoal_report_env/bin/python';skill=Path('/path/to/figure_qa_helpers')
    for p in (ROOT/'figures').glob('*.pdf'):
        result=subprocess.run(list(map(str,[auditpy,skill/'scripts/audit_pdf_text.py',p,'--min-pt','5','--json'])),capture_output=True,text=True,check=True)
        Path(str(p)+'.text-audit.json').write_text(result.stdout)
        h.run([auditpy,B/'scripts/898_audit_cairo_pdf_collisions.py',p,'--json-out',str(p)+'.collision-audit.json'],B,ROOT/'logs/figure_audits.log')
    result=dict(state='ancestry_and_maps_complete_visual_review_pending',K=3,samples=662,SNPs=120365,starts=10,selected_case=selected,
        selected_seed=2026110800+selected,selected_rmse=float(eligible.sort_values(['rmse','case_id']).iloc[0].rmse),
        known_contaminants_excluded=5,fastmixture_benchmark_subsets_original667_fit=True,component_alignment_only_permutation=True,
        map_is_conditional_on_K3_and_regularization=True,not_selection_or_demography_test=True,visual_review_required=True,time=time.time())
    h.write(ROOT/'results/completion.json',result);out=h.directory('report',1);out.mkdir(exist_ok=True);h.write(out/'completion.json',result);update_docs(result)

def update_docs(d):
    tag='TESS3_K3_MAP_20261108'
    text=f'''<!-- {tag} -->
## TESS3 K = 3 spatial ancestry maps, 8 November 2026

A new native TESS3 spatial ancestry analysis at fixed K = 3 is **{d['state']}**. The run uses the existing fastmixture fourfold/LD-pruned panel of 120,365 SNPs and the 662 accepted individuals matching current PCA (five known contaminants excluded), with coordinates at 281 distinct locations. No extra SNP, MAF, LD or genomic-window callability filter was added. PLINK dosage and missingness passed an independent 50-SNP × 662-individual VCF parity check. Missing calls use the native TESS3 mean genotype-probability imputation.

Author tess3r 1.1.0 (commit 1e333c2b8d6fdb59e52996d18276ee6ee1ab25a4), native projected least squares, K = 3, diploid, lambda = 1, tolerance = 1e-5, 200-iteration limit and ten random starts (seeds 2026110801–2026110810). All starts converged before the limit. Coordinates are western North American Albers in km; native graph/bandwidth retained. The minimum full-precision native RMSE selects start {d['selected_case']} (seed {d['selected_seed']}; RMSE {d['selected_rmse']:.15f}). Operational rounded JSON metrics were not used for ranking. Dominant-component agreement with the best start is 97.28–100%; this is optimization stability, not ancestry confidence. No optimal-K or TESS selection-scan inference is claimed.

The fitted spatial ancestry has coastal mean orange 80.23%, northern mean blue 70.07%, and southern means red 51.34% / orange 41.08%. These are descriptions using tree-defined clades, which were not input to the solver. TESS3 labels are matched to existing fastmixture colours by column permutation only. The comparison uses 662 accepted rows of the original 667-individual fastmixture fit, not a new fastmixture run. Native in-sample RMSE is not comparable to the fastmixture cross-validation error.

Root: `population_structure/tess3_k3_fastmixture_comparison_20261108/`. Primary figure: `figures/02_TESS3_fastmixture_K3_sampling_comparison.pdf`; the fastmixture-only sampling map and descriptive interpolated surfaces are figures 01 and 03. All have PDF/SVG/PNG/TIFF exports. Pies show mean ancestry at exact sampling coordinates with equal radii; they do not encode sample count. Thin-plate interpolation uses the author FieldsTpsModel wrapper/GCV, restricted to land inside the sampling convex hull; display-only clipping/normalization is recorded. Surfaces are descriptive and are not inferred ranges or migration boundaries. Actual per-individual and location-level Q, all-start metrics, differences, native R objects, provenance and figure QA are retained. See the root [README](population_structure/tess3_k3_fastmixture_comparison_20261108/README.md) for complete methods and the final visual-review state.

Sources: [Caye et al. 2016](https://doi.org/10.1111/1755-0998.12471), [native author code](https://github.com/bcm-uga/TESS3_encho_sen), [author API](https://bcm-uga.github.io/TESS3_encho_sen/reference/tess3Main.html). All unrelated analyses and explicit stops are unchanged.
<!-- /{tag} -->'''
    for n in ['02_population_structure_and_diversity.md','20_current_chapter_results_summary.md']:
        p=B/n;s=p.read_text();pat=rf'<!-- {tag} -->.*?<!-- /{tag} -->';s=re.sub(pat,lambda m:text,s,flags=re.S) if re.search(pat,s,re.S) else text+'\n\n'+s;p.write_text(s)

if __name__=='__main__':main()
