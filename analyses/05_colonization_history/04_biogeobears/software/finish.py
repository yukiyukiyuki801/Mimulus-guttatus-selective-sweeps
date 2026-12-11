#!/usr/bin/env python3
"""Complete fitted model tables, dated figures, 100 maps and automatic audits."""
from pathlib import Path
import csv,json,subprocess,os,sys,time
ROOT=Path(__file__).resolve().parent.parent;BASE=ROOT.parents[1]
SKILL=Path('/path/to/figure_qa_helpers/scripts')
PY=BASE/'tools/discoal_report_env/bin/python'
maximum=int(sys.argv[1]);assert maximum in [1,2]
OUT=ROOT/f'max{maximum}'; (OUT/'results').mkdir(exist_ok=True)
def run(args, log, env=None):
    with log.open('w') as f:
        subprocess.run([str(x) for x in args],stdout=f,stderr=subprocess.STDOUT,check=True,cwd=BASE,env=env)
def R(script,log):
    # Fixed shell program, all filenames passed as separate positional arguments.
    run(['bash','-c','source "$1"; export CH4_BASE_DIR="$2" BIOGEO_RUN_DIR="$3" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; exec Rscript "$4"',
      'bgb22',ROOT/'software/R_environment.sh',BASE,OUT,script],log)
def rows(p):return list(csv.DictReader(p.open(),delimiter='\t'))
def table(p, rr):
    with p.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]),delimiter='\t');w.writeheader();w.writerows(rr)
def audit(directory):
    qa=directory/'qa';qa.mkdir(exist_ok=True)
    for f in directory.glob('*.alignment-layout.json'):
        run([PY,SKILL/'audit_panel_alignment.py',f,'--json-out',qa/(f.stem+'.alignment.json'),'--strict'],qa/(f.stem+'.alignment.log'))
    for f in directory.glob('*.pdf'):
        run([PY,SKILL/'audit_pdf_text.py',f,'--min-pt','5','--json'],qa/(f.stem+'.font.json'))
        run([PY,BASE/'scripts/898_audit_cairo_pdf_collisions.py',f,'--json-out',qa/(f.stem+'.collision.json')],qa/(f.stem+'.collision.log'))

R(ROOT/'software/summarize_plot.R',OUT/'logs/summary_render.log')
attempts=[]
for model in ['DEC','DECJ','DIVALIKE','DIVALIKEJ','BAYAREALIKE','BAYAREALIKEJ']:
    ok=list((OUT/'runs'/model).glob('*/summary.tsv'));bad=list((OUT/'runs'/model).glob('*/failure.tsv'))
    assert len(ok)+len(bad)==3
    attempts.append(dict(model=model,usable_starts=len(ok),unsupported_starts=len(bad),
      status='usable' if ok else 'unsupported_state_space'))
table(OUT/'model_attempt_status.tsv',attempts)
nodes=rows(OUT/'dated_node_ages.tsv');lookup={x['node_label']:x for x in nodes}
modal=rows(OUT/'all_models_modal_node_ranges.tsv')
for x in modal:
    n=lookup[x['node_label']]
    for col in ['median_age_Ma','lower_025_Ma','upper_975_Ma']:x[col]=n[col]
table(OUT/'node_ages_and_modal_ranges.tsv',modal)
R(ROOT/'software/bsm.R',OUT/'logs/bsm.log')
audit(OUT/'figures');audit(OUT/'bsm_100/figures')
for name in ['summarize_plot.R','bsm.R']:
    run([PY,SKILL/'validate_figure.py',ROOT/'software'/name,'--backend','r'],OUT/'results'/f'{name}.source_validation.log')
best=rows(OUT/'model_comparison.tsv')[0]
summary=dict(state='fits_tables_100BSM_and_rendered_audits_complete',max_range=maximum,n_tips=22,
  selected_model=best['model'],AICc_weight=float(best['AICc_weight']),n_BSM=100,
  dating_scope='Conditional on one dated median gene-MRCA tree; branch durations in Ma',
  visual_review='pending',time=time.time())
(OUT/'results/completion.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
