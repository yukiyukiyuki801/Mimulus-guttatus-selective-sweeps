"""Render ranked North Relate dates only after both actual split CIs complete."""
from pathlib import Path
import collections,csv,fcntl,hashlib,json,math,os,subprocess,sys,time,traceback
sys.path.insert(0,str(Path(__file__).resolve().parent))
import resource_helpers as H

R=Path(__file__).resolve().parents[1];B=R.parents[1]
REL=B/'selection_scans/relate_north_fsc_initialNe_sensitivity_20261108'
MOM=B/'selection_scans/north_moments_fsc_matched_3epoch_20261109'
FSC=B/'fsc_north_reoptimization_20261109'
SKILL=Path('/path/to/figure_qa_helpers')
AUDITPY=B/'tools/discoal_report_env/bin/python'
RENV=B/'selection_scans/clues2_north_fst_trajectories_20261107/software/R_environment.sh'

def finite(x):
    try:return math.isfinite(float(x))
    except (ValueError,TypeError):return False

def split_record(engine,ci,point,model,n):
    lower=float(ci['lower95'] if 'lower95' in ci else ci['lower'])
    upper=float(ci['upper95'] if 'upper95' in ci else ci['upper'])
    assert n==100 and all(math.isfinite(x) and x>0 for x in [point,lower,upper]) and lower<=upper
    return dict(engine=engine,model=model,point=point,lower95=lower,upper95=upper,
        bootstrap_replicates=n,point_outside_bootstrap_interval=not lower<=point<=upper)

def read_splits():
    mc=H.read(MOM/'results/completion.json');fc=H.read(FSC/'results/completion.json')
    assert mc['bootstrap_replicates']==100 and fc['bootstrap_replicates']==100
    mrow=next(x for x in H.rows(MOM/'results/conditional_bootstrap_intervals.tsv') if x['parameter']=='split_generations')
    frow=next(x for x in H.rows(FSC/'results/bootstrap_conditional_intervals.tsv') if x['parameter']=='TSPLIT')
    mp=next(x for x in H.rows(MOM/'results/model_comparison.tsv') if x['model']==mc['winner'])
    mb=H.rows(MOM/'results/block_bootstrap_parameters.tsv');fb=H.rows(FSC/'results/bootstrap_joint_estimates.tsv')
    assert len(mb)==len(fb)==100
    import numpy as np
    for rr,key,lo,hi in [(mb,'split_generations',float(mrow['lower95']),float(mrow['upper95'])),(fb,'TSPLIT',float(frow['lower']),float(frow['upper']))]:
        a=np.array([float(x[key]) for x in rr]);assert np.isfinite(a).all() and (a>0).all()
        assert np.allclose(np.quantile(a,[.025,.975]),[lo,hi],rtol=1e-9,atol=1e-6)
    return [split_record('moments',mrow,float(mp['split_generations']),mc['winner'],len(mb)),
        split_record('FSC',frow,float(fc['point_split_generations']),fc['working_AIC_winner'],len(fb))]

def category(a,b,lo,hi):
    return 'pre' if a>hi else 'post' if b<lo else 'ambiguous'

def source_data(splits):
    rows=H.rows(REL/'results/old_new_marker_age_comparison.tsv');out=[];missing=[]
    for q in rows:
        valid=str(q['new_date_available']).lower()=='true' and all(finite(q[k]) and float(q[k])>0 for k in ['new_allele_age_median','new_allele_age_lower95','new_allele_age_upper95'])
        if not valid:missing.append(q);continue
        lo,age,hi=(float(q[k]) for k in ['new_allele_age_lower95','new_allele_age_median','new_allele_age_upper95'])
        assert lo<=age<=hi
        out.append(dict(marker_recipe=q['marker_kind'],target=q['target'],window_class=q['diploshic_class'],
            task_id=int(q['task_id']),unique_mutation_id=int(q['unique_mutation_id']),chrom=q['chrom'],position1=int(q['position1']),
            ancestral=q['ancestral_proxy'],derived=q['dated_derived_base'],age_median=age,age_lower95=lo,age_upper95=hi,
            diploshic_score=float(q['diploshic_winning_score'])))
    assert len(rows)==2286 and len(out)==1183 and len(missing)==1103
    counts=collections.Counter(x['marker_recipe'] for x in out)
    assert counts=={'maximum_Hudson_FST_sensitivity':625,'native_default_top1_iSAFE':558}
    group=collections.defaultdict(list)
    for q in out:group[q['marker_recipe'],q['target']].append(q)
    for key,rr in group.items():
        assert len(rr)==len({q['unique_mutation_id'] for q in rr}),'Duplicate SNP within a target/recipe'
        rr.sort(key=lambda q:(q['age_median'],q['chrom'],q['position1']))
        for rank,q in enumerate(rr,1):q['age_rank']=rank
    H.table(R/'results/ranked_marker_ages.tsv',out)
    H.table(R/'results/missing_marker_observations.tsv',missing)
    slots=[];present={(int(q['task_id']),q['marker_kind']) for q in rows}
    for w in H.read(REL/'design/windows.json'):
        for recipe in ['maximum_Hudson_FST_sensitivity','native_default_top1_iSAFE']:
            if (int(w['task_id']),recipe) not in present:slots.append(dict(w,marker_recipe=recipe,reason='original_marker_not_available'))
    assert len(slots)==140;H.table(R/'results/original_missing_marker_slots.tsv',slots)
    H.write(R/'results/plot_metadata.json',dict(full_windows_by_target=dict(collections.Counter(
        w['target'] for w in H.read(REL/'design/windows.json'))),dated_observations=len(out),
        missing_with_marker=len(missing),missing_without_marker=len(slots)))
    H.table(R/'results/split_reference_intervals.tsv',splits)
    joined=[]
    for q in out:
        for s in splits:joined.append(dict(q,split_engine=s['engine'],split_model=s['model'],
            interval_assignment=category(q['age_lower95'],q['age_upper95'],s['lower95'],s['upper95']),
            split_point_assignment=category(q['age_lower95'],q['age_upper95'],s['point'],s['point'])))
    H.table(R/'results/interval_classifications.tsv',joined)
    summaries=[]
    for key in sorted({(x['marker_recipe'],x['target'],x['window_class'],x['split_engine']) for x in joined}):
        rr=[x for x in joined if (x['marker_recipe'],x['target'],x['window_class'],x['split_engine'])==key];cc=collections.Counter(x['interval_assignment'] for x in rr)
        summaries.append(dict(marker_recipe=key[0],target=key[1],window_class=key[2],split_engine=key[3],
            dated=len(rr),unique_mutations=len({x['unique_mutation_id'] for x in rr}),**{k:cc[k] for k in ['pre','post','ambiguous']},
            **{k+'_fraction':cc[k]/len(rr) for k in ['pre','post','ambiguous']}))
    H.table(R/'results/interval_classification_summary.tsv',summaries)
    return out

def report(_):
    splits=read_splits();rows=source_data(splits)
    paths=[REL/'results/old_new_marker_age_comparison.tsv']
    for root in [MOM,FSC]:paths += [root/'results/completion.json']+list((root/'results').glob('*bootstrap*interval*.tsv'))
    H.write(R/'design/completed_CI_input_hashes.json',{str(p):H.digest(p) for p in paths})
    H.run(['bash','-c','source "$1"; Rscript "$2" "$3"','ranked_ages',RENV,R/'software/plot_ranked_ages.R',R],B,R/'logs/render.log')
    audits=[]
    for pdf in sorted((R/'figures').glob('*.pdf')):
        name=pdf.stem
        if name.endswith('collision-audit'):continue
        text_audit=subprocess.run(list(map(str,[AUDITPY,SKILL/'scripts/audit_pdf_text.py',pdf,'--min-pt','5','--json'])),capture_output=True,text=True,check=True)
        (R/'figures'/f'{name}.text-audit.json').write_text(text_audit.stdout)
        H.run([AUDITPY,SKILL/'scripts/audit_figure_collisions.py',pdf,'--json-out',R/'figures'/f'{name}.collision-audit.json',
            '--overlay-pdf',R/'figures'/f'{name}.collision-audit.pdf','--strict'],R,R/'logs'/f'{name}.collision.log')
        audits.append(name)
    assert len(audits)==2
    done=dict(state='figures_complete_visual_review_pending',dated_observations=len(rows),unique_mutations=1000,
        panels_each=4,figures=audits,split_intervals=splits,conditional_Relate_age_intervals=True,
        age_sampler_convergence_established=False,classification_not_joint_posterior=True,time=time.time())
    H.write(R/'results/completion.json',done);H.write(H.directory('report',1)/'completion.json',done)
    docs(done)

def docs(done=None):
    text='North ranked Relate plots are configured to render automatically after both current split CIs complete.'
    if done:text='Both split CIs are complete; ranked Relate plots and automated QA are complete. Final visual review remains.'
    marker='NORTH_RELATE_RANKED_SPLIT_CI_FIGURES_20261109'
    block=f'''<!-- {marker} -->
## North allele-age rank plots with split CI bands

{text} Root `selection_scans/relate_north_split_CI_ranked_plots_20261109/`. Exact completed FSC-initialized Relate mutation ages are reused; no genealogy or mutation inference changes. Two figures,FST primary and iSAFE secondary,each four panels:ancestral/derived rows,moments/FSC columns. SNPs ordered by median age within group/recipe; shared order across demographic columns. Bluehard/orangesoft,medianpoints,conditional95%agebounds,diPloSHICscorepointsize; actual100-block split95%CIbackgroundgreybandandpointsplitdashedline. Full bounds retained on log-generationaxis. Source tables preserve all dated/missing/absent marker slots; shared mutations are not independent. Native figure export R PDF/SVG/PNG/TIFF, sourcevalidation/finalviewportalignment/text/collisionaudits; finalvisualreviewnotclaimedautomatically. Parent completion and100valid bootstrapresamples required for each engine; no historical or placeholder CI substitution. Current age intervals remain conditional and MCMC convergence unestablished. CI-overlap classifications use allelelower>splitupper→pre,alleleupper<splitlower→post,otherwiseambiguous; not a jointposterior test. Figures and counts appear under this root when complete; monitors recover only resource interruptions, preserving inputs/seeds/stops.
<!-- /{marker} -->
'''
    for name in ['23_relate_tmrca_sweep_windows.md','20_current_chapter_results_summary.md']:
        p=B/name;s=p.read_text();start=f'<!-- {marker} -->';end=f'<!-- /{marker} -->'
        if start in s:a=s.index(start);z=s.index(end,a)+len(end);s=s[:a]+block+s[z:]
        else:s+='\n\n'+block
        p.write_text(s)

def tick():
    H.verify()
    if H.stopped():return 'stopped'
    parents={}
    for label,root in [('moments',MOM),('FSC',FSC)]:
        done=(root/'results/completion.json').exists();stop=(root/'design/USER_STOPPED.json').exists()
        if stop and not done:
            H.write(R/'results/status.json',dict(state='parent_stopped',parent=label,time=time.time()));return 'stopped'
        parents[label]=done
    state='waiting_for_split_CIs'
    if all(parents.values()):
        read_splits()
        if H.ensure('report',[1]):return 'complete'
        state='rendering_and_QA'
    H.write(R/'results/status.json',dict(state=state,parent_completion=parents,time=time.time(),
        monitor=os.environ.get('SLURM_JOB_ID'),no_placeholder_bands=True))
    return state

def main():
    mode=sys.argv[1]
    if mode=='launch':print(H.launch_monitor());return
    if mode=='monitor':
        with (R/'design/monitor.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);started=time.time()
            while not H.stopped():
                try:
                    if tick() in ['complete','stopped']:return
                except Exception:
                    H.write(R/'results/monitor_error.json',dict(error=traceback.format_exc(),time=time.time()));raise
                if time.time()-started>20*3600:H.launch_monitor(after=os.environ['SLURM_JOB_ID']);return
                time.sleep(60)
        return
    assert mode=='report';i=int(sys.argv[2]);d=H.directory('report',i);d.mkdir(parents=True,exist_ok=True)
    with (d/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);H.verify();assert not H.stopped()
        if H.done('report',i):return
        report(i)

if __name__=='__main__':main()
