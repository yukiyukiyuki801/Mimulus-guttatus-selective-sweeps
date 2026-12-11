"""Collect immutable native trajectory outputs and draw all figures in R."""
from pathlib import Path
import csv,gzip,json,os,subprocess,sys,time,re
import numpy as np
ROOT=Path(__file__).resolve().parents[1];B=ROOT.parents[1]
sys.path.insert(0,str(ROOT/'software'))
import resource_helpers as h
FIGSKILL=Path('/path/to/figure_qa_helpers')
AUDITPY=B/'tools/discoal_report_env/bin/python'

def main():
    assert not h.stopped(),'User stopped';h.verify()
    rr=[];allcurves=[];groups={};cases=h.cases()
    fields=['marker_id','case_id','target','window_class','generations_ago','mean','median','lower95','upper95','point_type']
    with gzip.open(ROOT/'results/all_frequency_summaries.tsv.gz','wt') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader()
        for c in cases:
            q=h.read(h.directory('trajectory',c['case_id'])/'completion.json');assert q['state']=='complete'
            assert h.digest(q['summary'])==q['summary_sha256']
            r={k:c[k] for k in ('case_id','marker_id','target','chrom','position1','preferred_model','diploshic_winning_score','isafe_rank','isafe_score','target_frequency','paired_frequency','delta_AIC_constant_minus_two','weak_AIC_separation')}
            r.update(window_class=c['diploshic_class'],selection_display=','.join(f'{v:.5g}' for v in c['selection']),preferred_fit_flags=';'.join(c['preferred_fit_flags']),
                trajectory_flags=';'.join(q['flags']),inferred_generation1_mean=q['inferred_generation1_mean'],observed_present_frequency=q['observed_present_frequency'],
                logLR_parity_error=q['logLR_parity_error'],seconds=q['seconds'],source_fit=c['source_fit'],summary=q['summary'],snapshots=q['snapshots'])
            rr.append(r);curve=[]
            with gzip.open(q['summary'],'rt') as sf:
                for s in csv.DictReader(sf,delimiter='\t'):
                    w.writerow(dict(marker_id=c['marker_id'],case_id=c['case_id'],target=c['target'],window_class=c['diploshic_class'],**s))
                    curve.append((int(s['generations_ago']),float(s['mean'])))
            key=c['target'],c['diploshic_class'];groups.setdefault(key,[]).append(curve)
    h.table(ROOT/'results/trajectory_marker_summary.tsv',rr)
    rows=[]
    for (target,klass),curves in groups.items():
        a=np.array(curves);assert np.all(a[:,:,0]==a[0,:,0])
        for j,t in enumerate(a[0,:,0]):
            vv=a[:,j,1];lo,med,hi=np.quantile(vv,[.25,.5,.75]);rows.append(dict(target=target,window_class=klass,generations_ago=int(t),n=len(vv),median_mean=float(med),q25=float(lo),q75=float(hi)))
    h.table(ROOT/'results/class_trajectory_summaries.tsv',rows)
    env=B/'selection_scans/clues2_north_fst_trajectories_20261107/software/R_environment.sh'
    # These are fixed project-controlled paths, passed as positional shell args.
    h.run(['bash','-c','source "$1"; Rscript "$2" "$3"','report',env,ROOT/'software/plot_trajectories.R',ROOT],B,ROOT/'logs/plotting.log')
    pdfs=[ROOT/'figures/coast_isafe_AIC_selected_trajectories.pdf']+sorted((ROOT/'figures/atlas_pages').glob('page_*.pdf'))
    for pdf in pdfs:
        out=subprocess.run(list(map(str,[AUDITPY,FIGSKILL/'scripts/audit_pdf_text.py',pdf,'--min-pt','5','--json'])),capture_output=True,text=True,check=True)
        Path(str(pdf)+'.text-audit.json').write_text(out.stdout)
        h.run([AUDITPY,B/'scripts/898_audit_cairo_pdf_collisions.py',pdf,'--json-out',str(pdf)+'.collision-audit.json'],B,ROOT/'logs/figure_audits.log')
    # Merge, without redrawing, the R-generated vector atlas pages.
    merge=ROOT/'software/merge_atlas.py'
    h.run([AUDITPY,merge,ROOT],B,ROOT/'logs/figure_audits.log')
    result=dict(state='data_and_figures_complete_visual_review_pending',trajectories_complete=len(rr),
        constant_preferred=sum(r['preferred_model']=='constant' for r in rr),two_epoch_preferred=sum(r['preferred_model']=='two_epoch' for r in rr),
        near_present_warning=sum(abs(r['inferred_generation1_mean']-r['observed_present_frequency'])>.05 for r in rr),
        any_preferred_fit_flags=sum(bool(r['preferred_fit_flags']) for r in rr),parent_fits_unchanged=True,
        statistical_interpretation='Conditional on exact fitted selection and AIC-selected model; not s/model uncertainty or full mutation histories',
        visual_review_required_before_manuscript_use=True,time=time.time())
    update_docs(result)
    h.write(ROOT/'results/trajectory_completion.json',result)
    out=ROOT/'runs/report_0001';out.mkdir(parents=True,exist_ok=True);h.write(out/'completion.json',result)

def update_docs(r):
    tag='CLUES2_ISAFE_AIC_TRAJECTORIES_20261108'
    text=f'''<!-- {tag} -->
## Current North iSAFE trajectories under fitted selection models, 8 November 2026

User authorized trajectories after the selection-only fits. Isolated root `{ROOT.relative_to(B)}/` reuses the same exact candidate SNPs, called-tip genealogies and coalescent inputs. No optimization, marker substitution, allele flipping, background refit or tree sampling is repeated. All392 usable markers are reconstructed:300constant-preferred and92two-epoch-preferred. Native horizon50,000generations, boundary20,000,df450,h0.5,mu1.5e-8,generation1year remain unchanged. Exact full-precision MLE coefficients are used. The interval is conditional frequency uncertainty across native histories/genealogy samples; it does not integrate uncertainty in selection coefficients or model choice. Native likelihood/trajectory math is unchanged; a streaming tree sum saves memory and sparse native time columns save disk. Small native parity fixtures and per-marker frozen-logLR agreement are required. The first native column is one generation ago; time0 is a separately identified observed conditioning frequency, without an invented interval.

Current state: **{r['state']}**, {r['trajectories_complete']}/392 complete. Preferred-fit flags remain in tables and plots. These markers are group-enriched iSAFE candidates, not validated causal alleles; ordinary focal CLUES2 does not explicitly model migration. Curves show the recent50k history, not mutation lifetimes or adaptive origins. Old huge1.1M branch remains stopped.

Main figure: [{(ROOT/'figures/coast_isafe_AIC_selected_trajectories.pdf').name}]({(ROOT/'figures/coast_isafe_AIC_selected_trajectories.pdf').relative_to(B)}). All-marker atlas: [{(ROOT/'figures/coast_isafe_all_marker_trajectory_atlas.pdf').name}]({(ROOT/'figures/coast_isafe_all_marker_trajectory_atlas.pdf').relative_to(B)}). Source tables: `results/trajectory_marker_summary.tsv`, `all_frequency_summaries.tsv.gz`, `class_trajectory_summaries.tsv`; conditional frequency posterior snapshots retained per marker. Each thin main curve is one marker mean; thick curves and shading are the across-marker median/IQR, not a posterior interval. Atlas bands are per-marker pointwise95% conditional frequency intervals.

Native method: [CLUES2 author implementation](https://github.com/avaughn271/CLUES2). Production code, contracts, input hashes, recovery and QA records remain under the isolated root. Data/figure generation can complete automatically; human panel review remains explicit before manuscript use.
<!-- /{tag} -->'''
    for name in ('36_CLUES2_allele_trajectory_analysis_plan.md','20_current_chapter_results_summary.md'):
        p=B/name;s=p.read_text();pattern=rf'<!-- {tag} -->.*?<!-- /{tag} -->'
        s=re.sub(pattern,lambda m:text,s,flags=re.S) if re.search(pattern,s,re.S) else text+'\n\n'+s
        tmp=p.with_name(p.name+f'.{os.getpid()}.tmp');tmp.write_text(s);tmp.replace(p)

if __name__=='__main__':main()
