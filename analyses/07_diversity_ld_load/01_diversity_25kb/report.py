"""Collect native components, derive summaries, and update current-window joins."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/"pixy_2.2.4"))
sys.path.insert(0,str(Path(__file__).resolve().parent/"runtime_vendor"))
import csv,json,math,sys,time,subprocess,re,os,gzip
import numpy as np,pandas as pd
import pixy.calc as calc
ROOT=Path(__file__).resolve().parents[1];B=ROOT.parents[1];sys.path.insert(0,str(ROOT/'software'))
import resource_helpers as h

def save(df,name):df.to_csv(ROOT/'results'/name,sep='\t',index=False,na_rep='NA')
def rank_flags(df,keys,metric,lower=False):
    result=df.copy();result['empirical_top1pct']=False;result['empirical_top5pct']=False
    for _,d in result.groupby(keys,observed=True):
        good=d[d.pass_primary&np.isfinite(d[metric])]
        if len(good)==0:continue
        for q,label in [(.01,'empirical_top1pct'),(.05,'empirical_top5pct')]:
            cutoff=good[metric].quantile(q if lower else 1-q);keep=good[metric]<=cutoff if lower else good[metric]>=cutoff
            result.loc[good.index,label]=keep
    return result

def aggregate_group(d):
    sums=['physical_bp','mask_callable_bp','source_records_in_mask','observed_sites','sites_called_ge50pct','sites_called_ge80pct',
          'segregating_sites','segregating_sites_ge50pct','segregating_sites_ge80pct','total_called_chromosomes','pi_count_diffs','pi_count_comparisons',
          'pi_count_missing','theta_w_raw','theta_w_observed_sites','tajima_raw_pi','tajima_raw_theta','tajima_nsum','tajima_mutations','tajima_sites']
    z=d.copy();z['parent_start0']=(z.start0//50000)*50000
    out=z.groupby(['chrom','parent_start0','group'],observed=True)[sums].sum(min_count=1).reset_index().rename(columns={'parent_start0':'start0'})
    out['end0']=out.start0+out.physical_bp;out['full_width']=out.physical_bp==50000;out['mask_callable_fraction']=out.mask_callable_bp/out.physical_bp
    out['mask_pass30']=out.mask_callable_fraction>=.3;out['mask_pass40']=out.mask_callable_fraction>=.4
    out['pi']=out.pi_count_diffs/out.pi_count_comparisons;out['theta_w']=out.theta_w_raw/out.theta_w_observed_sites
    out['tajima_stdev']=[calc.calc_tajima_d_stdev(int(n),int(s),int(m)) if np.isfinite(n+s+m) and s>0 else np.nan for n,s,m in zip(out.tajima_nsum,out.tajima_sites,out.tajima_mutations)]
    out['tajimas_d']=(out.tajima_raw_pi-out.tajima_raw_theta)/out.tajima_stdev
    out['pass_primary']=out.full_width&out.mask_pass30&(out.observed_sites>0)
    return out

def annotate_windows(universe):
    path=Path('/gpfs/gibbs/project/coughlan/shared/genomes/ref/annotations/Mguttatusvar_IM62_797_v3.1.gene.gff3.gz')
    genes={};cds={}
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            a=line.rstrip().split('\t')
            if len(a)!=9 or a[2] not in ('gene','CDS'):continue
            chrom=a[0];s=int(a[3])-1;e=int(a[4])
            if a[2]=='gene':
                attrs=dict(x.split('=',1) for x in a[8].split(';') if '=' in x)
                genes.setdefault(chrom,[]).append((s,e,attrs.get('Name',attrs.get('ID',''))))
            else:cds.setdefault(chrom,[]).append((s,e))
    #Union overlapping transcripts/CDS intervals before counting physical coding bp.
    for chrom,rr in cds.items():
        merged=[]
        for s,e in sorted(rr):
            if merged and s<=merged[-1][1]:merged[-1]=(merged[-1][0],max(e,merged[-1][1]))
            else:merged.append((s,e))
        cds[chrom]=merged
    out=[]
    for z in universe[['chrom','start0','end0']].drop_duplicates().itertuples(index=False):
        gg=[x for x in genes.get(z.chrom,[]) if x[0]<z.end0 and x[1]>z.start0]
        bp=sum(max(0,min(e,z.end0)-max(s,z.start0)) for s,e in cds.get(z.chrom,[]) if s<z.end0 and e>z.start0)
        out.append(dict(chrom=z.chrom,start0=z.start0,end0=z.end0,gene_count=len(gg),gene_density_per_Mb=len(gg)*1e6/(z.end0-z.start0),
            coding_bp=bp,coding_fraction=bp/(z.end0-z.start0),overlapping_genes=';'.join(x[2] for x in gg)))
    h.write(ROOT/'results/gene_annotation_provenance.json',dict(path=str(path),sha256=h.digest(path),CDS_transcript_intervals_union=True))
    return pd.DataFrame(out)

def prediction_join(groups):
    root=B/'selection_scans/diploshic_single_cnn_s001_20261101/groups';pieces=[];provenance=[]
    for name in groups.group.unique():
        p=root/name/'production/results/evaluation1500/empirical_scores.tsv'
        if not p.exists():provenance.append(dict(group=name,state='current_prediction_not_yet_available'));continue
        q=pd.read_csv(p,sep='\t');q['group']=name;q=q.rename(columns={'target_start0':'sweep_start0','min_callable_fraction':'sweep_context_min_callable'})
        assert not q.duplicated(['chrom','sweep_start0']).any();pieces.append(q);provenance.append(dict(group=name,path=str(p),sha256=h.digest(p)))
    pred=pd.concat(pieces,ignore_index=True);z=groups.copy();z['sweep_start0']=(z.start0//50000)*50000
    z=z.merge(pred,on=['chrom','sweep_start0','group'],how='left',validate='many_to_one')
    h.write(ROOT/'results/current_sweep_prediction_provenance.json',provenance)
    return z,pred

def write_regions(df,keys,metric):
    for cutoff in ['empirical_top1pct','empirical_top5pct']:
        regions=[]
        for vals,d in df[df[cutoff]&df.pass_primary].groupby(keys+['chrom'],observed=True):
            if not isinstance(vals,tuple):vals=(vals,)
            s=e=None;n=0;best=[]
            for row in d.sort_values('start0').itertuples(index=False):
                if e is not None and row.start0>e:
                    regions.append(dict(zip(keys+['chrom'],vals),start0=s,end0=e,windows=n,extreme_value=float(min(best) if metric in ('pi','tajimas_d') else max(best))))
                    s=None;n=0;best=[]
                if s is None:s=int(row.start0)
                e=int(row.end0);n+=1;best.append(getattr(row,metric))
            if s is not None:regions.append(dict(zip(keys+['chrom'],vals),start0=s,end0=e,windows=n,extreme_value=float(min(best) if metric in ('pi','tajimas_d') else max(best))))
        if regions:save(pd.DataFrame(regions),f'{metric}_{cutoff}_contiguous_regions.tsv')

def overlap_block_intervals(joined):
    out=[];rng=np.random.default_rng(2026110830)
    for group,d in joined[joined.pass_primary&joined.predicted_class.notna()&joined.GEA_any_top1pct.notna()].groupby('group',observed=True):
        d=d.groupby(['chrom','sweep_start0','predicted_class'],observed=True).agg(hit=('GEA_any_top1pct','max')).reset_index()
        d['block']=d.chrom+':'+(d.sweep_start0//1000000).astype(str)
        for klass in ['hard','soft']:
            x=d[d.predicted_class.isin([klass,'neutral'])].copy()
            x['case']=x.predicted_class==klass
            if x.case.nunique()<2:continue
            blocks=list(x.groupby('block',observed=True));array=[]
            for name,z in blocks:
                array.append([int((z.case&z.hit).sum()),int((z.case&~z.hit).sum()),int((~z.case&z.hit).sum()),int((~z.case&~z.hit).sum())])
            a=np.asarray(array);tot=a.sum(axis=0)
            logOR=lambda t:np.log((t[0]+.5)*(t[3]+.5)/((t[1]+.5)*(t[2]+.5)))
            draws=np.array([logOR(a[rng.integers(0,len(a),len(a))].sum(axis=0)) for _ in range(2000)])
            ci=np.exp(np.quantile(draws,[.025,.975]));out.append(dict(group=group,comparison=klass+'_vs_neutral',
                case_GEA=tot[0],case_noGEA=tot[1],neutral_GEA=tot[2],neutral_noGEA=tot[3],
                odds_ratio_Haldane=float(np.exp(logOR(tot))),block95lower=ci[0],block95upper=ci[1],blocks_1Mb=len(a),
                units='onecurrent50kbsweeppredictionpergroup;GEA=anyassessable25kbhalf;conditionaldescriptiveoverlap'))
    if out:save(pd.DataFrame(out),'current_sweep_GEA_overlap_1Mb_block_intervals.tsv')

def main():
    h.verify();assert not h.stopped()
    frames={}
    for label in ['group','pair','pbs']:
        frames[label]=pd.concat([pd.read_csv(h.directory('chrom',i)/f'{label}_stats_25kb.tsv.gz',sep='\t') for i in range(1,15)],ignore_index=True)
    g,p,pb=frames['group'],frames['pair'],frames['pbs']
    assert len(g)==13568*6 and len(p)==13568*15 and len(pb)==13568*4
    assert int(g[(g.group==g.group.iloc[0])&g.full_width&g.mask_pass30].shape[0])==9953
    save(g,'group_stats_25kb.tsv.gz');save(p,'pair_stats_25kb.tsv.gz');save(pb,'pbs_stats_25kb.tsv.gz')
    qc=[]
    for name,d in g.groupby('group',observed=True):
        z=d[d.pass_primary];qc.append(dict(group=name,full_mask30_windows=int((d.full_width&d.mask_pass30).sum()),
            estimator_windows=len(z),observed_sites_total=int(z.observed_sites.sum()),mask_callable_bp=int(z.mask_callable_bp.sum()),
            median_observed_over_mask=float(z.observed_over_mask_callable.median()),median_observed_sample_fraction=float(z.mean_called_fraction_at_observed_sites.median()),
            median_segregating_SNPs_ge50pct=float(z.segregating_sites_ge50pct.median()),
            fraction_lt50SNP=float((z.segregating_sites_ge50pct<50).mean()),
            fraction_actual_observed_fraction_lt30=float((z.observed_callable_fraction<.3).mean()),
            finite_pi=int(np.isfinite(z.pi).sum()),finite_tajimaD=int(np.isfinite(z.tajimas_d).sum())))
    save(pd.DataFrame(qc),'group_estimator_QC_summary.tsv')
    for metric,low in [('pi',True),('tajimas_d',True),('theta_w',True)]:
        ranked=rank_flags(g,['group'],metric,low);save(ranked,f'{metric}_25kb_outliers.tsv.gz');write_regions(ranked,['group'],metric)
    for metric in ['fst','dxy']:
        ranked=rank_flags(p,['group1','group2'],metric);save(ranked,f'{metric}_25kb_outliers.tsv.gz');write_regions(ranked,['group1','group2'],metric)
    pblong=[]
    for role in ['focal','comparison','reference']:
        d=pb.copy();d['branch_role']=role;d['group']=d[role];d['pbs']=d['pbs_'+role];pblong.append(d)
    pblong=rank_flags(pd.concat(pblong,ignore_index=True),['pbs_id','branch_role'],'pbs');save(pblong,'pbs_branch_25kb_outliers.tsv.gz')
    write_regions(pblong,['pbs_id','branch_role'],'pbs')
    joined,pred=prediction_join(g)
    within={}
    for region in ['coast','north','south']:
        names=sorted(x for x in g.group.unique() if x.startswith(region+'_'));within[region]=names
    pairjoin=[]
    for region,names in within.items():
        d=p[(p.group1==names[0])&(p.group2==names[1])][['chrom','start0','fst','dxy','hudson_num','hudson_den','dxy_count_diffs','dxy_count_comparisons']].copy();d['region']=region;pairjoin.append(d)
    joined['region']=joined.group.str.split('_').str[0];joined['status']=np.where(joined.group.str.contains('_anc_'),'ancestral','derived')
    joined=joined.merge(pd.concat(pairjoin),on=['chrom','start0','region'],how='left',validate='many_to_one',suffixes=('','_withinpair'))
    gea=pd.read_csv(h.directory('gea',1)/'all_PC_author_WZA_25kb.tsv.gz',sep='\t');save(gea,'GEA_author_WZA_25kb.tsv.gz')
    combined=gea.groupby(['chrom','start0'],observed=True).agg(GEA_any_top1pct=('empirical_top1pct','max'),GEA_any_top5pct=('empirical_top5pct','max'),
        GEA_best_approximate_q=('approximate_qvalue_across_PCs','min'),GEA_max_SNPs=('SNPs','max')).reset_index()
    joined=joined.merge(combined,on=['chrom','start0'],how='left',validate='many_to_one');save(joined,'current_sweep_diversity_GEA_integrated_25kb.tsv.gz')
    annotations=annotate_windows(g);save(annotations,'gene_CDS_annotations_25kb.tsv')
    joined=joined.merge(annotations,on=['chrom','start0','end0'],how='left',validate='many_to_one');save(joined,'current_sweep_diversity_GEA_integrated_25kb.tsv.gz')
    #User subsequently authorized both newphysical25kb H12 and the preserved
    #native400-SNP track. Wait for its small companion table; do not silently
    #publish a final integrated table lacking the authorized haplotype fields.
    companion=B/'selection_scans/h12_25kb_callable30_and_400snp_20261108'
    path=companion/'results/H12_physical25kb_and_native400_center_track.tsv.gz'
    while not path.exists():
        assert not h.stopped(),'User stopped'
        h.write(ROOT/'results/waiting_for_H12_companion.json',dict(state='waiting',path=str(path),heartbeat=time.time()))
        time.sleep(45)
    hap=pd.read_csv(path,sep='\t',usecols=['chrom','start0','group','H1','H12','H2','H2H1','n_phased_markers','n_within_group_segregating_markers',
        'pass_primary','native_w400_count','native_w400_median_H12','native_w400_max_H12','native_w400_median_H2H1','native_w400_median_span_bp','native_w400_any_top5pct_original'])
    hap=hap.rename(columns={'H1':'H12scan_H1_25kb','H12':'H12_25kb','H2':'H12scan_H2_25kb','H2H1':'H2H1_25kb','pass_primary':'H12_25kb_pass_primary'})
    joined=joined.merge(hap,on=['chrom','start0','group'],how='left',validate='one_to_one')
    save(joined,'current_sweep_diversity_GEA_integrated_25kb.tsv.gz')
    h.write(ROOT/'results/H12_companion_provenance.json',dict(path=str(path),sha256=h.digest(path),physical25kb_statistics=True,
        native400_fields='Separatelylabelledcenter-trackannotations,notH12computedover25kb',source_phasing_unchanged=True))
    overlap_block_intervals(joined)
    summaries=[]
    for (name,klass),d in joined[joined.pass_primary&joined.predicted_class.notna()].groupby(['group','predicted_class'],observed=True):
        eligible=d.GEA_any_top1pct.notna();summaries.append(dict(group=name,predicted_class=klass,windows25kb=len(d),
            independent_sweep50kb_ids=d[['chrom','sweep_start0']].drop_duplicates().shape[0],
            median_pi=float(d.pi.median()),median_tajimaD=float(d.tajimas_d.median()),median_FST=float(d.fst.median()),median_dxy=float(d.dxy.median()),
            GEA_assessable25kb=int(eligible.sum()),GEA_top1pct_overlapping25kb=int(d.loc[eligible,'GEA_any_top1pct'].sum())))
    save(pd.DataFrame(summaries),'current_sweep_class_comparison_25kb.tsv')
    #50kb sensitivity is recomputed from summable components, never meanTajimaD/FST.
    gg=aggregate_group(g);save(gg,'group_stats_50kb_component_sensitivity.tsv.gz')
    gg['sweep_start0']=gg.start0;model=gg.merge(pred,on=['chrom','sweep_start0','group'],how='left',validate='one_to_one')
    model['region']=model.group.str.split('_').str[0];model['status']=np.where(model.group.str.contains('_anc_'),'ancestral','derived')
    save(model,'current_sweep50kb_independent_model_table.tsv.gz')
    #Explicit data-availability strata avoid silently discarding unestimable rows.
    sensitivity=[]
    for name,d in g.groupby('group',observed=True):
        for threshold in [.3,.4]:
            z=d[d.full_width&(d.mask_callable_fraction>=threshold)]
            sensitivity.append(dict(group=name,window_bp=25000,callable_threshold=threshold,windows=len(z),median_pi=float(z.pi.median()),median_tajimasD=float(z.tajimas_d.median()),median_observed_fraction=float(z.observed_callable_fraction.median())))
    for name,z in gg[gg.pass_primary].groupby('group',observed=True):sensitivity.append(dict(group=name,window_bp=50000,callable_threshold=.3,windows=len(z),median_pi=float(z.pi.median()),median_tajimasD=float(z.tajimas_d.median())))
    save(pd.DataFrame(sensitivity),'window_scale_callability_sensitivity.tsv')
    env=B/'selection_scans/clues2_north_fst_trajectories_20261107/software/R_environment.sh'
    h.run(['bash','-c','source "$1"; Rscript "$2" "$3"','plot',env,ROOT/'software/plot.R',ROOT],B,ROOT/'logs/plot.log')
    skill=Path('/path/to/figure_qa_helpers');auditpy=B/'tools/discoal_report_env/bin/python'
    for pdf in sorted((ROOT/'figures').glob('*.pdf')):
        out=subprocess.run(list(map(str,[auditpy,skill/'scripts/audit_pdf_text.py',pdf,'--min-pt','5','--json'])),capture_output=True,text=True,check=True)
        Path(str(pdf)+'.text-audit.json').write_text(out.stdout)
        h.run([auditpy,B/'scripts/898_audit_cairo_pdf_collisions.py',pdf,'--json-out',str(pdf)+'.collision-audit.json'],B,ROOT/'logs/figure_audits.log')
    result=dict(state='numeric_and_R_outputs_complete_visual_review_pending',group_rows=len(g),pair_rows=len(p),pbs_rows=len(pb),
        mask30_full_width_windows=9953,window_bp=25000,native_pixy='2.2.4',observed_invariant_sites_used=True,
        low_SNP_rows_retained=True,no_unobserved_sites_filled_reference=True,original_analyses_preserved=True,
        numerical_and_data_QC=str(ROOT/'results/group_estimator_QC_summary.tsv'),time=time.time())
    h.write(ROOT/'results/completion.json',result);out=ROOT/'runs/report_0001';out.mkdir(exist_ok=True);h.write(out/'completion.json',result)
    update_docs(result)

def update_docs(status):
    tag='WINDOW25_CALLABLE30_EXECUTION_20261108'
    text=f'''<!-- {tag} -->
##25kb /30%callable recalculation: authorized execution,8November2026

User authorized the staged plan. Current root: `selection_scans/window_stats_25kb_callable30_20261108/`; controller `software/controller.py`. State: **{status.get('state','running')}**. The source all-sites SNP+invariant genotypes are processed using the unmodified native pixy2.2.4 calculator functions (tagcommitd268837c2e9bf4095c39e274a1dfa1deb0a31cf1), with a custom single-pass extraction/checkpoint wrapper to avoid writing another large all-sites VCF. Independent hand-formula fixtures and bounded actual source checks precede14chromosome release. Missing genotypes remain missing;DP<3or partialdiploidGT is masked. The exact six-focal SNPable/failed-variant mask governs both SNP/invariant inclusion and physical exposure. Main mask-cohort>=30%(>=7500bp/full25kb); actual group/pair observed exposure is reported separately. Low-SNP windows are retained; undefined estimates remainNA. No generic minimumSNP filter silently removes diversity minima.

Outputs after completion include six-group pi/thetaW/TajimaD, all15HudsonFST/dXYpairs with the originalsevencontrastsidentified, fourPBS triads(allthreebranches), outliers/current5%diPloSHIC joins, nativeauthorweighted/SNP-number-calibratedWZA25kb, a new integrated table, component-derived50kb sensitivity and Rfigures. GEA retains the originalMAF05parentpanel and explicit5-SNP windowminimum; empiricalBF ranks and WZA q-values are approximations, not a new independently simulated nullFDR. Current50kb sweep IDs remainoneprediction each. Existing BayPass SNP optimization/classifiers/demography/Relate/CLUES2/tree analyses are preserved. NoSNP/allele genealogy is rerun for this grid change. Numerical and source/input manifests, warnings and resource-recovery records remain in the root. Per-window checkpoints preserve completed work after technical interruptions.

Existing filter inventory with sources and distinctions is in05under `WINDOW_FILTER_INVENTORY_20261108`. The earlier planning-only statements are historical and superseded by this execution authorization. Final values/figures must be read from `results/completion.json` and outputtables; this launch is not an analysis result.
<!-- /{tag} -->'''
    for name in ['05_selection_detection.md','02_population_structure_and_diversity.md','22_gea_baypass_wza_analysis.md','20_current_chapter_results_summary.md']:
        p=B/name;s=p.read_text();pat=rf'<!-- {tag} -->.*?<!-- /{tag} -->'
        s=re.sub(pat,lambda m:text,s,flags=re.S) if re.search(pat,s,re.S) else text+'\n\n'+s;p.write_text(s)

if __name__=='__main__':main()
