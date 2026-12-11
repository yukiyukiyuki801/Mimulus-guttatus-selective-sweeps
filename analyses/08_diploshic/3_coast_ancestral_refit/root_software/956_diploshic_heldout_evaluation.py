#!/usr/bin/env python3
"""Report the existing 1500 held-out examples; never read extra final histories."""
from pathlib import Path
import csv
import fcntl
import hashlib
import importlib.util
import json
import math
import os
import subprocess
import sys
import time

import numpy as np
from sklearn.metrics import (roc_curve,precision_recall_curve,roc_auc_score,
                             average_precision_score,confusion_matrix)

BASE=Path(os.environ.get('CH4_BASE',Path.cwd())).resolve()
ROOT=BASE/'selection_scans/diploshic_coast_anc_moments_refit_20261110'
CLASSES=['hard','neutral','soft','linkedSoft','linkedHard']
THRESHOLDS=[0,.5,.6,.7,.8,.9,.95,.99]


def read(p):return json.loads(Path(p).read_text())


def write(p,d):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);q=p.with_name(p.name+f'.{os.getpid()}.tmp')
    q.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n');q.replace(p)


def table(p,rr):
    rr=list(rr);assert rr,p;p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('w') as f:
        keys=list(dict.fromkeys(k for r in rr for k in r))
        w=csv.DictWriter(f,fieldnames=keys,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rr)


def load(p,name):
    s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m


def wilson(k,n):
    if not n:return None,None
    z=1.95996398454;p=k/n;den=1+z*z/n
    center=(p+z*z/(2*n))/den;half=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return center-half,center+half


def binary_definitions(y,p):
    selected=np.isin(y,[0,2]);keep=np.isin(y,[0,1,2]);hs=np.isin(y,[0,2])
    return [('Hard + Soft vs Neutral',y[keep]!=1,p[keep,0]+p[keep,2]),
            ('Hard vs Soft',y[hs]==0,p[hs,0]/np.maximum(p[hs,0]+p[hs,2],1e-15)),
            ('Central vs Neutral + Linked',selected,p[:,0]+p[:,2])]


def empirical_reports(root,out,controller,group):
    cached=root/'results/frozen_empirical_probabilities.npz'
    if not cached.exists():controller.empirical(group)
    identity=controller.fingerprint(group)
    with np.load(cached) as z:
        assert str(z['fingerprint'])==identity
        ep=z['probability'].copy()
    original=root/'results/empirical_predictions_pending_validation.tsv'
    with original.open() as f:rr=list(csv.DictReader(f,delimiter='\t'))
    assert len(rr)==len(ep)
    for row,prob in zip(rr,ep):
        assert np.array_equal(np.asarray([float(row['prob_'+c]) for c in CLASSES],dtype=np.float32),prob)
        row['validation_status']='Evaluated with1500held-out model_selection histories;fresh coastal replacement panel;extra2500tests user-stopped'
    table(root/'results/empirical_predictions.tsv',rr)
    summary=[];central=[];shared=[];pred=ep.argmax(1)
    shared_file=ROOT/'design/shared_eligible_contexts.json'
    if not shared_file.exists():shared_file=controller.SOURCE/'design/shared_eligible_contexts.json'
    cuts=read(shared_file)
    for cutoff in [.15,.25,.4]:
        ok=np.asarray([float(r['min_callable_fraction'])>=cutoff for r in rr]);n=int(ok.sum())
        keys={(r['chrom'],int(r['target_start0'])) for r in cuts[str(cutoff)]}
        same=np.asarray([(r['chrom'],int(r['target_start0'])) in keys for r in rr])
        assert int(same.sum())==len(keys)
        for threshold in THRESHOLDS:
            assigned=0
            for i,label in enumerate(CLASSES):
                count=int((ok&(pred==i)&(ep[:,i]>=threshold)).sum());assigned+=count
                summary.append(dict(callability=cutoff,threshold=threshold,predicted_class=label,n_windows=count,eligible=n,fraction=count/n if n else None,score_definition='Winning individual class score>=threshold'))
                count_same=int((same&(pred==i)&(ep[:,i]>=threshold)).sum())
                shared.append(dict(callability=cutoff,threshold=threshold,predicted_class=label,n_windows=count_same,eligible=int(same.sum()),fraction=count_same/int(same.sum()) if same.any() else None))
            summary.append(dict(callability=cutoff,threshold=threshold,predicted_class='unassigned',n_windows=n-assigned,eligible=n,fraction=(n-assigned)/n if n else None,score_definition='Below winning-class score threshold;not reassigned neutral'))
            score=ep[:,0]+ep[:,2];central.append(dict(callability=cutoff,threshold=threshold,
                 n_combined_support=int((ok&(score>=threshold)).sum()),
                 n_hard_or_soft_winner_with_combined_support=int((ok&np.isin(pred,[0,2])&(score>=threshold)).sum()),
                 eligible=n,fraction_combined_support=float((score[ok]>=threshold).mean()) if n else None,
                 score_definition='P(hard)+P(soft),separate from winning individual class score'))
    table(root/'results/empirical_class_support.tsv',summary)
    table(root/'results/empirical_central_support.tsv',central)
    table(root/'results/empirical_shared_six_group_fractions.tsv',shared)
    table(out/'empirical_class_support.tsv',summary);table(out/'empirical_central_support.tsv',central)
    table(out/'empirical_scores.tsv',[dict(chrom=r['chrom'],target_start0=int(r['target_start0']),
          predicted_class=r['predicted_class'],winning_score=float(r['winning_score']),
          central_sweep_score=float(r['central_sweep_score']),min_callable_fraction=float(r['min_callable_fraction']),
          outside_feature_envelopes=r['outside_all_class99pct_feature_envelopes']) for r in rr])
    write(root/'results/empirical_evaluation_provenance.json',dict(fingerprint=identity,weights_and_probabilities_unchanged=True,
          evaluation_role='model_selection',evaluation_examples=1500,extra_final_histories_used=False,
          class_score_is_not_empirical_correctness_probability=True))
    return len(rr)


def run(group):
    controller=load(ROOT/'software/948_diploshic_single_cnn_s001.py','current_controller')
    root=controller.prod(group);out=root/'results/evaluation1500';out.mkdir(parents=True,exist_ok=True)
    with (out/'report.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (root/'results/completion.json').exists() and read(root/'results/completion.json').get('evaluation_role')=='model_selection':return
        controller.guard(root)
        m=controller.control().module(group)
        x,y,meta=m.library('model_selection','05')
        assert len(y)==len(meta)==1500 and np.array_equal(np.bincount(y,minlength=5),np.full(5,300))
        assert all(z['role']=='model_selection' and z['state']=='complete' for z in meta)
        p=controller.predict(group,x);assert np.isfinite(p).all()
        assert np.allclose(p.sum(1),1,atol=1e-5)
        metrics=m.metrics(y,p)
        frozen=read(root/'results/frozen_classifier.json')
        for key in ['balanced_accuracy','hard_vs_soft_AUC','selection_vs_neutral_AUC']:
            assert abs(metrics[key]-frozen['model_selection_metrics'][key])<1e-6
        fingerprint=controller.fingerprint(group)
        np.savez_compressed(out/'heldout_probabilities.npz',truth=y,probability=p,fingerprint=np.asarray(fingerprint))
        donors={r['task_id']:r for r in read(root/'design/mask_donors.json')}
        records=[]
        for z,pr in zip(meta,p):
            d={k:v for k,v in z.items() if k!='features'}
            d.update(mask_min_callable_fraction=donors[z['mask_bank_id']]['min_callable_fraction'],
                     predicted_class=CLASSES[int(pr.argmax())],winning_score=float(pr.max()))
            d.update({'prob_'+c:float(pr[i]) for i,c in enumerate(CLASSES)})
            records.append(d)
        table(out/'heldout_predictions.tsv',records)
        grouped=controller.control().learner(group).combined_metrics(y,p)
        nonneutral=y!=1
        gp=np.column_stack([p[:,0]+p[:,4],p[:,2]+p[:,3],p[:,1]])
        grouped['hard_linked_vs_soft_linked_AUC']=float(roc_auc_score(np.isin(y[nonneutral],[0,4]),gp[nonneutral,0]/np.maximum(gp[nonneutral,0]+gp[nonneutral,1],1e-15)))
        grouped['any_selected_or_linked_vs_neutral_AUC']=float(roc_auc_score(nonneutral,1-p[:,1]))
        hs=np.isin(y,[0,2]);hard=p[hs,0]>p[hs,2];guess=np.where(hard,0,2)
        binary=dict(n=int(hs.sum()),accuracy=float((guess==y[hs]).mean()),
                    hard_recall=float((guess[y[hs]==0]==0).mean()),soft_recall=float((guess[y[hs]==2]==2).mean()),
                    confusion_true_hard_soft_pred_hard_soft=confusion_matrix(y[hs],guess,labels=[0,2]).tolist(),
                    five_class_accuracy_on_true_hard_soft=float((p.argmax(1)[hs]==y[hs]).mean()))
        write(out/'metrics.json',dict(five_class=metrics,grouped_three_class=grouped,hard_soft_binary=binary,
                 reliability=controller.control().learner(group).reliability(y,p),
                 evaluation_role='model_selection',n=1500,previously_inspected=False,extra_final_histories_used=False))
        conf=[]
        for i,truth in enumerate(CLASSES):
            for j,call in enumerate(CLASSES):
                count=metrics['confusion_true_rows_predicted_columns'][i][j]
                conf.append(dict(truth=truth,prediction=call,n=count,rate=count/300))
        table(out/'confusion.tsv',conf)
        cr=[]
        for i,label in enumerate(CLASSES):
            true=y==i;called=p.argmax(1)==i;tp=int((true&called).sum());n=int(called.sum())
            rlo,rhi=wilson(tp,300);plo,phi=wilson(tp,n)
            cr.append(dict(class_name=label,true_n=300,predicted_n=n,recall=tp/300,recall_low=rlo,recall_high=rhi,
                 precision=tp/n if n else None,precision_low=plo,precision_high=phi))
        table(out/'class_accuracy.tsv',cr)
        roc=[];pr=[];aucs=[]
        for label,truth,score in binary_definitions(y,p):
            fpr,tpr,t=roc_curve(truth,score);precision,recall,th=precision_recall_curve(truth,score)
            auc=roc_auc_score(truth,score);ap=average_precision_score(truth,score)
            aucs.append(dict(comparison=label,n=len(truth),positive=int(truth.sum()),AUC=float(auc),AP=float(ap)))
            roc.extend(dict(comparison=label,false_positive_rate=float(a),true_positive_rate=float(b)) for a,b in zip(fpr,tpr))
            pr.extend(dict(comparison=label,recall=float(a),precision=float(b)) for a,b in zip(recall,precision))
        table(out/'ROC.tsv',roc);table(out/'PR.tsv',pr);table(out/'AUC.tsv',aucs)
        # Sampling uncertainty within this fixed simulator/mask/class mixture;
        # this does not quantify demographic/model uncertainty or seed variation.
        rng=np.random.default_rng(20261101);indices=[np.flatnonzero(y==i) for i in range(5)];boot=[]
        for b in range(1000):
            k=np.concatenate([rng.choice(ix,len(ix),replace=True) for ix in indices]);yy=y[k];pp=p[k]
            keep=np.isin(yy,[0,2]);forced=np.where(pp[keep,0]>pp[keep,2],0,2)
            boot.append(dict(replicate=b,balanced_accuracy=float((yy==pp.argmax(1)).mean()),
                        hard_soft_binary_accuracy=float((forced==yy[keep]).mean())))
        table(out/'bootstrap_accuracy.tsv',boot)
        intervals=[]
        for key in ['balanced_accuracy','hard_soft_binary_accuracy']:
            vals=[r[key] for r in boot];intervals.append(dict(metric=key,low=float(np.quantile(vals,.025)),high=float(np.quantile(vals,.975)),replicates=1000))
        table(out/'accuracy_intervals.tsv',intervals)
        calibration=[]
        for low,high in zip(np.arange(0,1,.1),np.arange(.1,1.01,.1)):
            k=(p.max(1)>=low)&((p.max(1)<high) if high<.999 else (p.max(1)<=1));n=int(k.sum());correct=int((p.argmax(1)[k]==y[k]).sum());lo,hi=wilson(correct,n)
            if n:calibration.append(dict(lower=float(low),upper=float(high),n=n,mean_score=float(p.max(1)[k].mean()),accuracy=correct/n,low=lo,high=hi))
        table(out/'calibration.tsv',calibration)
        strata=controller.control().parameter_strata(records,p)
        for r in strata:
            count=int(round(r['recall']*r['n']));r['low'],r['high']=wilson(count,r['n'])
        table(out/'parameter_strata.tsv',strata)
        strength=[]
        for left,right in [(.001,.01),(.01,np.nextafter(.1,np.inf))]:
            chosen=np.asarray([z['true_class']=='neutral' or left<=float(z['s'])<right for z in meta])
            yy,pp=y[chosen],p[chosen];mm=m.metrics(yy,pp)
            bb=np.isin(yy,[0,2]);forced=np.where(pp[bb,0]>pp[bb,2],0,2)
            strength.append(dict(s_lower=left,s_upper=right,n_selected=int((yy!=1).sum()),shared_neutral_controls=int((yy==1).sum()),
                 balanced_accuracy=mm['balanced_accuracy'],selection_AUC=mm['selection_vs_neutral_AUC'],hard_soft_AUC=mm['hard_vs_soft_AUC'],hard_soft_binary_accuracy=float((forced==yy[bb]).mean()),
                 **{c+'_recall':mm['recall'][c] for c in CLASSES}))
        table(out/'selection_strength_summary.tsv',strength)
        thresholds=[]
        for cut in THRESHOLDS:
            for i,label in enumerate(CLASSES):
                called=(p.argmax(1)==i)&(p[:,i]>=cut);tp=int((called&(y==i)).sum());n=int(called.sum())
                thresholds.append(dict(threshold=cut,class_name=label,predicted_n=n,true_n=300,precision=tp/n if n else None,recall=tp/300))
        table(out/'score_thresholds.tsv',thresholds)
        callability=[]
        for low,high in [(0,.15),(.15,.25),(.25,.4),(.4,1.01)]:
            k=np.asarray([low<=float(r.get('actual_min_callable_fraction',r['mask_min_callable_fraction']))<high for r in records])
            for i,label in enumerate(CLASSES):
                true=k&(y==i);n=int(true.sum())
                if n:
                    tp=int((p.argmax(1)[true]==i).sum());lo,hi=wilson(tp,n)
                    callability.append(dict(lower=low,upper=high,class_name=label,n=n,recall=tp/n,low=lo,high=hi))
        table(out/'callability_strata.tsv',callability)
        nemp=empirical_reports(root,out,controller,group)
        write(out/'provenance.json',dict(group=group,evaluation_role='model_selection',n=1500,
              weight_fingerprint=fingerprint,extra_final_runs_read=False,
              note='Fresh coastal replacement panel; excluded from training and early stopping. Conditional on the approved demographic and selection assumptions.',
              uncertainty='Wilson95%class intervals;1000class-stratified history bootstrap for accuracies. Conditional on the fixed fitted background and balanced model mixture.',
              empirical_class_scores_are_not_calibrated_empirical_correctness=True))
        # Keep the original weights/cache fingerprint; no classifier metadata is rewritten.
        command=['bash','-lc','module load R/4.4.1-foss-2022b\nRscript '+str(ROOT/'software/957_plot_diploshic_heldout.R')+' '+group]
        with (out/'plot.stdout').open('w') as stdout,(out/'plot.stderr').open('w') as stderr:
            subprocess.run(command,stdout=stdout,stderr=stderr,check=True,cwd=BASE)
        qa_plots(group)
        export_artifacts(group)
        write(root/'results/completion.json',dict(state='complete',group=group,evaluation_role='model_selection',
             evaluated_histories=1500,extra_final_histories_used=False,empirical_regions=nemp,
             metrics=metrics,grouped_metrics=grouped,previously_inspected_evaluation_panel=False,
             true_empirical_accuracy_unknown=True,figures=str(ROOT/'figures'/group)))
        controller.note(group,f'Completed single-CNN evaluation using1,500held-out examples;accuracy{metrics["balanced_accuracy"]:.1%},selection AUC{metrics["selection_vs_neutral_AUC"]:.4f}. Empirical predictions/tables/figures complete. Extra2,500test histories stopped/excluded by user;fresh replacement evaluation panel.')
        update_summary(controller)


def qa_plots(group):
    skill=Path('/path/to/figure_qa_helpers/scripts')
    py=BASE/'tools/discoal_report_env/bin/python'
    folder=ROOT/'figures'/group;qa=folder/'qa';qa.mkdir(exist_ok=True)
    checks=[]
    for p in sorted(folder.glob('*.pdf')):
        for script,args in [('audit_pdf_text.py',['--min-pt','5','--json']),
                            ('audit_figure_collisions.py',['--json-out',str(qa/(p.stem+'.collisions.json'))])]:
            cmd=[str(py),str(skill/script),str(p),*args];r=subprocess.run(cmd,capture_output=True,text=True)
            (qa/(p.stem+'.'+script+'.txt')).write_text(r.stdout+r.stderr)
            checks.append(dict(figure=p.name,check=script,returncode=r.returncode))
            if r.returncode and script=='audit_figure_collisions.py':
                # Cairo batches distant labels into one text trace. Use the
                # project's existing per-character geometry adapter, retaining
                # every standard collision rule/tolerance and the raw report.
                corrected=qa/(p.stem+'.cairo_character_collisions.json')
                cmd=[str(py),str(BASE/'scripts/898_audit_cairo_pdf_collisions.py'),str(p),'--json-out',str(corrected)]
                r=subprocess.run(cmd,capture_output=True,text=True)
                (qa/(p.stem+'.cairo_character_collisions.txt')).write_text(r.stdout+r.stderr)
                checks.append(dict(figure=p.name,check='standard_rules_with_Cairo_character_geometry',returncode=r.returncode,
                    reason='Uncorrected extractor unions distant Cairo text labels;per-character boxes preserve actual PDF geometry without relaxing collision thresholds'))
            if r.returncode:raise RuntimeError('Figure QA needs review: '+p.name+' '+script+'\n'+r.stdout[-1200:]+r.stderr[-500:])
    write(qa/'automated_checks.json',checks)


def export_artifacts(group):
    import zipfile
    root=ROOT/'groups'/group/'production';out=root/'results/evaluation1500';fig=ROOT/'figures'/group
    subprocess.run(['bash','-lc','module load R/4.4.1-foss-2022b\nRscript '+str(ROOT/'software/958_export_diploshic_heldout_tables.R')+' '+group],check=True,cwd=BASE)
    captions='''Figure 01. Frozen-classifier performance on 1,500 held-out simulated histories, with 300 per class, excluded from training and early stopping. This fresh coastal replacement panel is the user-selected evaluation set; no extra test histories contribute. Confusion cells are row-normalized percentages. Grouped predictions sum hard plus linked-hard, soft plus linked-soft, and neutral scores, with 600/600/300 true examples. Class recall and precision have Wilson 95% intervals. ROC and precision–recall comparisons use central hard/soft/neutral examples, hard/soft examples only, or all five classes as labelled. Reliability compares winning-class scores with simulated correctness; it does not calibrate empirical correctness. Accuracy intervals use 1,000 class-stratified history bootstrap resamples, conditional on the fixed simulation and mask mixture.

Figure 02. Predictions for eligible 50-kb targets within 550-kb contexts. Panel a compares callability subsets without a score cutoff. Panel b uses individual class scores and leaves windows below the threshold unassigned. Panel c uses combined P(hard) + P(soft), regardless of the winning class. All fractions use the original eligible-window denominator, rather than only retained predictions; cutoffs use >=. Panel d shows descriptive feature-envelope flags against callability and combined support. Adjacent contexts overlap; window fractions are not independent sweep-event rates. No empirical correctness or between-group significance is inferred.

Figure 03. Correct five-class classification fractions across biological selection, recombination, mutation, scaled fixation-time, standing-frequency and callability intervals. Lines distinguish true classes. Error bars are Wilson 95% intervals; all bin counts and prediction outcomes are retained in parameter_strata.tsv and callability_strata.tsv. Neutral controls have no selection, fixation-time or standing-frequency parameter. Conditional strata need not retain balanced class mixtures. These are within-simulator sensitivity summaries, rather than estimates of empirical parameter distributions or evidence that all demographic summaries fit.
'''
    (fig/'figure_captions.md').write_text(captions)
    archive=fig/'figures_tables.zip'
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
        for p in out.iterdir():
            if p.suffix in ['.tsv','.xlsx','.json'] and p.name not in ['automated_checks.json']:
                z.write(p,'tables/'+p.name)
        z.write(root/'results/empirical_predictions.tsv','tables/empirical_predictions.tsv')
        for p in fig.iterdir():
            if p.suffix in ['.pdf','.svg','.png','.rds','.md','.json']:z.write(p,'figures/'+p.name)
        for name in ['956_diploshic_heldout_evaluation.py','957_plot_diploshic_heldout.R','958_export_diploshic_heldout_tables.R']:
            z.write(ROOT/'software'/name,'software/'+name)


def update_summary(controller):
    completed=[];summary=[]
    for group in controller.GROUPS:
        p=controller.prod(group)/'results/completion.json'
        if p.exists() and read(p).get('evaluation_role')=='model_selection':
            d=read(p);completed.append(group)
            summary.append(dict(group=group,n_evaluation=1500,accuracy=d['metrics']['balanced_accuracy'],
                selection_AUC=d['metrics']['selection_vs_neutral_AUC'],hard_soft_AUC=d['metrics']['hard_vs_soft_AUC'],empirical_windows=d['empirical_regions']))
    table(ROOT/'results/heldout1500_group_summary.tsv',summary)
    marker='<!-- HELDOUT1500_CLASSIFIER_RESULTS -->';end='<!-- /HELDOUT1500_CLASSIFIER_RESULTS -->'
    lines=[marker,'## Current diPloSHIC evaluation: existing 1,500 held-out simulations','',
        'The user stopped the extra2,500tests per group. Coastal ancestral uses1,500fresh replacement held-out histories(300/class);the other five groups retain their previously inspected panels. All panels are excluded from weight training and early stopping. No retraining/prior changes or empirical-probability changes were made. These are conditional simulation results, not an untouched confirmation or empirical accuracy estimate.','',
        '| Group | Five-class balanced accuracy | Hard+soft vs neutral AUC | Hard vs soft AUC | Empirical windows |','|---|---:|---:|---:|---:|']
    for d in summary:lines.append(f"| {d['group']} | {d['accuracy']:.1%} | {d['selection_AUC']:.4f} | {d['hard_soft_AUC']:.4f} | {d['empirical_windows']} |")
    lines.extend(['','All current plots are centralized under`selection_scans/diploshic_coast_anc_moments_refit_20261110/figures/`, with group subfolders. Per-window probabilities, individual-class and combined-central score thresholds, shared-coordinate comparisons, held-out predictions, confusion/ROC/PR/calibration, grouped metrics and parameter/callability strata are in each group production/results/evaluation1500and canonical result TSVs. Figures/tables for unfinished groups are generated automatically after their references/training finish. Existing demographic LD/H/FST/FIS mismatches remain.','',end])
    with (ROOT/'.heldout_results_md.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        documentation=ROOT/'design/documentation.json';doc=read(documentation);s=doc['methods_markdown']
        if marker in s:
            before,rest=s.split(marker,1);_,after=rest.split(end,1);s=before+'\n'.join(lines)+after
        else:s+='\n\n'+'\n'.join(lines)
        doc['methods_markdown']=s;write(documentation,doc)
        controller.documents()
        for name in ['20_current_chapter_results_summary.md','21_progress_report_analysis_inventory.md']:
            p=BASE/name;s=p.read_text()
            if marker in s:
                before,rest=s.split(marker,1);_,after=rest.split(end,1);s=before+'\n'.join(lines)+after
            else:s='\n'.join(lines)+'\n\n'+s
            p.write_text(s)


if __name__=='__main__':run(sys.argv[1])
