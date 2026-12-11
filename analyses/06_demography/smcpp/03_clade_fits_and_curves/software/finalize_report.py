"""Publish actual native completion/figure inventories; no biological validation claim."""
from common import *
import fcntl,re,time

def finalize():
    inventory=table(R/'results/history_inventory.tsv');assert len(inventory)==18
    assert (R/'results/native_completion.json').exists()
    manifest=read(R/'design/figure_workflow_20261115/export_manifest_all.json');assert len(manifest)==8
    rows=[]
    for d in read(R/'design/datasets.json'):
        m=R/f'results/models/{d["id"]}.final.json';curve=table(R/f'results/curves/{d["id"]}.tsv')
        y=[float(x['Ne']) for x in curve];x=[float(x['year']) for x in curve];peak=max(range(len(y)),key=y.__getitem__)
        rows.append(dict(dataset=d['id'],n_individuals=d['n_individuals'],retained_fourfold_L=int(next(q['L'] for q in table(R/'results/input_summary.tsv') if q['dataset']==d['id'])),parent_fourfold_L=d['expected_L'],selected_regularization=read(R/f'results/selected/{d["id"]}.json')['regularization'],youngest_Ne=y[0],maximum_Ne=y[peak],maximum_Ne_year=x[peak],oldest_tabulated_year=max(x),model_sha256=sha(m),point_history_only=True,demographic_adequacy_established=False))
    tsv(R/'results/final_history_point_summary.tsv',rows)
    date=time.strftime('%Y-%m-%d %H:%M:%S %Z')
    marker='CH4_SMCPP_NATIVE_AND_FIGURES_COMPLETE'
    section=f'''<!-- {marker} -->
## SMC++ native histories and comparison exports complete ({date})

All18 final native histories are available:14 completed histories reused unchanged,plus4 representative-sample replacements. North/Coast/South each use their saved30 individuals;whole-guttatus uses the saved90 union (30/clade). The4 replacements have12 fresh held-out regularization evaluations and4 fresh all-chromosome refits;the14 reused datasets retain their42 original evaluations and14 completed refits. Each final penalty is the highest native held-out-chromosome likelihood among4/5/6;the saved topology_split seed20260617 memberships replace only these4 sample sets. Accepted parental Stairway fourfold coordinates,original observed/missing genotypes,mu1.5e-8 andone-year generations are retained;subset AN/AC and observed exposure are re-audited without a new missingness filter or invariant fill.

Eight final R comparison families cover species,six groups,three clades andthe three-panel comparison,each with compressed-log/linear time andlog Ne. Automated rendered glyph/collision/alignment audits passed;final visual review remains separately recorded. No SMC++ bootstrap CI was estimated or drawn. [Three-panel compressed-log PDF](smcpp_runs/smcpp_hierarchical_subsampled_20261117/figures/00_all_comparisons_log_time.pdf);[linear-time PDF](smcpp_runs/smcpp_hierarchical_subsampled_20261117/figures/00_all_comparisons_linear_time.pdf);[figure index](smcpp_runs/smcpp_hierarchical_subsampled_20261117/README_figures.md).

Native computation/graphics completion does not establish demographic adequacy or robust peak magnitudes. Large/penalty-sensitive Ne peaks,sparse fourfold linkage information,population structure andcommon mutation/year scaling remain explicit limitations. No smaller Ne fit was substituted to improve appearance. Numerical corrections/precomputation and checkpoint-recovery evidence are retained underdesign/. [Actual point summaries](smcpp_runs/smcpp_hierarchical_subsampled_20261117/results/final_history_point_summary.tsv);[history inventory](smcpp_runs/smcpp_hierarchical_subsampled_20261117/results/history_inventory.tsv). Original FSC,moments,Relate,classifiers,Stairway outputs andexplicit stops remain unchanged.
<!-- /{marker} -->'''
    with (B/'.pairwise_demography_docs.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        for name in ['AGENTS.md','03_demographic_history_and_colonization.md','20_current_chapter_results_summary.md','47_smcpp_matched_fourfold_demography.md']:
            p=B/name;s=p.read_text();start=f'<!-- {marker} -->';end=f'<!-- /{marker} -->'
            s=re.sub(re.escape(start)+'.*?'+re.escape(end),section,s,flags=re.S) if start in s else section+'\n\n'+s
            p.write_text(s)
    p=R/'README.md';s=p.read_text();start=f'<!-- {marker} -->';end=f'<!-- /{marker} -->'
    s=re.sub(re.escape(start)+'.*?'+re.escape(end),section,s,flags=re.S) if start in s else s.split('\n',1)[0]+'\n\n'+section+'\n\n'+s.split('\n',1)[1];p.write_text(s)
    lines=['# SMC++ final comparison figures','',f'All18 native histories complete;exports updated {date}.','', '|Comparison|Compressed-log time|Linear time|','|---|---|---|']
    for prefix,label in [('00_all_comparisons','All3 levels'),('01_species','All9 species'),('02_six_groups','Six focal groups'),('03_three_clades','Three clades (30 representatives each)')]:lines.append(f'|{label}|[PDF](figures/{prefix}_log_time.pdf)|[PDF](figures/{prefix}_linear_time.pdf)|')
    lines+=['','Each family also has editable SVG,PNG300dpi andTIFF600dpi. All Ne axes are logarithmic;curves use the native point estimates and full tabulated ranges. No bootstrap confidence intervals were estimated. Ancestral/derived styles and clade colours match Stairway comparisons. Compressed-log time labels exact0 asPresent;linear time is also available.','', 'Rendered automated QA passed;visual-review evidence is separate under design/figure_workflow_20261115/qa/. Completed-only interim species figures remain labelled interim and are superseded by the full nine-species families above.','', 'Large Ne peaks remain unvalidated demographic features. See README.md for exact inputs/settings and limitations;results/final_history_point_summary.tsv contains all18 actual point summaries.']
    (R/'README_figures.md').write_text('\n'.join(lines)+'\n')
