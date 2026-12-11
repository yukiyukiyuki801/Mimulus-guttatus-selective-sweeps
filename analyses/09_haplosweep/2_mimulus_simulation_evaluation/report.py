"""Incremental numerical reporting, then final evaluation figures and checks."""
from pathlib import Path
import json, time, re, subprocess
import numpy as np
import pandas as pd
import resource_helpers as H
from analyze import verify_report

TAG='HAPLOSWEEP_PARTIAL_SNP_EVALUATION_20261122'
TABLES=['confusion','performance','summary','detection','AUC','parameter_strata','ROC',
        'availability','attempt_states','founder_audit']

def md(d):
    def fmt(x):
        if pd.isna(x):return 'NA'
        return f'{x:.4g}' if isinstance(x,(float,np.floating)) else str(x)
    return '| '+' | '.join(d.columns)+' |\n|'+ '|'.join(['---']*len(d.columns))+'|\n'+''.join(
        '| '+' | '.join(fmt(x) for x in row)+' |\n' for row in d.itertuples(index=False,name=None))

def update_notes(text):
    block='<!-- '+TAG+' -->\n'+text+'\n<!-- /'+TAG+' -->\n'
    for name in ['AGENTS.md','09_hard_soft_sweep_test.md','20_current_chapter_results_summary.md',
                 '43_hardsoft_colonization_hypotheses.md']:
        path=H.B/name
        if not path.exists():continue
        # All chapter writers use atomic replace; retain unrelated sections.
        source=path.read_text();pattern=r'<!-- '+TAG+r' -->.*?<!-- /'+TAG+r' -->\n?'
        source=re.sub(pattern,lambda m:block,source,flags=re.S) if re.search(pattern,source,re.S) else block+'\n'+source
        temp=path.with_name(path.name+'.haplosweep_paper.tmp');temp.write_text(source);temp.replace(path)

def progress(force=False):
    verify_report();cohorts=H.read(H.ROOT/'design/cohorts.json')
    completed=[(i,c) for i,c in enumerate(cohorts,1) if H.done('analyze',i)]
    statefile=H.ROOT/'results/report_progress.json'
    if not force and statefile.exists() and H.read(statefile).get('cohorts_completed')==len(completed):return
    for table in TABLES:
        pieces=[]
        for i,c in completed:
            p=H.directory('analyze',i)/(table+'.tsv')
            if not p.exists() or p.stat().st_size<3:continue
            try:pieces.append(pd.read_csv(p,sep='\t'))
            except pd.errors.EmptyDataError:pass
        if pieces:pd.concat(pieces,ignore_index=True).to_csv(H.ROOT/'results'/(table+'.tsv'),sep='\t',index=False)
    state='complete' if len(completed)==len(cohorts) else 'running'
    text=f'''### HaploSweep partial-sweep SNP evaluation, 22 November 2026

State: **{state}**, {len(completed)}/{len(cohorts)} cohorts evaluated. Root: `selection_scans/haplosweep_paper_evaluation_20261122/`.
This is the new paper-style incomplete-sweep SNP evaluation. The older complete-sweep/window-max experiment remains separate and is not the paper's headline accuracy.

The published CHB/CEU/YRI controls use 2-Mb msms loci, sample sizes 206/198/216 haplotypes, mutation 2.5e-8, recombination 1.25e-8, selection intensity 2Nref*s uniform50–1000, onset uniform0–2000 generations, hard initial frequency uniform0–0.001 and soft uniform0.01–0.2. Exactly one represented sampled founder is required for hard; at least two for soft; current sampled selected frequency must be0.05–0.95. Reference counts are100,000/truth in the full human controls; separate tests are1000/truth. Reduced-n human, equilibrium and six Mimulus baselines use10,000 reference/truth and1000 independent test/truth. Fifteen cohorts total,1,305,000 planned retained histories; biological rejections and unavailable scores remain counted separately.

Mimulus controls retain the frozen own-group moments history and cited mu/r/s priors,550kb contexts,200-SNP clustering per side and250kb extensions; the selected allele remains partial. These first controls are ideal true-phase, panmictic histories and are not an empirical adequacy certificate for structure, selfing or inferred phase. Equilibrium controls combine the stated equilibrium history with the human-reference selection priors; they are not the paper's entire fixed-parameter power grid.

Known selected SNPs are scored directly. The primary paper comparison reports significant hard/soft truth SNPs at nominalP<0.01, including neutral predictions as errors, and uses the200 nearest reference points in(|iHSL|,sign-selected RiHS). Both iHSL and RiHSL gates are reported. All-attempted detection/recovery, complete neutral/hard/soft confusion, finite-score availability, Wilson95% intervals, ROC/AUC and selection/frequency/time strata accompany that conditional accuracy. Balanced simulated precision is not an empirical posterior or FDR.

Source code is pinned. Read-only endpoint/founder observers preserve same-seed trajectories and genotypes. Sampled founder counts, rather than the total historical origin counter, determine truth. Saved selected cases are audited at the same seed; original payloads remain in SQLite founder_audit tables. Hash-seed collisions are excluded before fitting/evaluation, with exact reasons and reduced independent denominators. Resource failures replay the same case; no artificial concurrency cap. Public/priority use is authorized.

Important reconstruction limits: the repository does not release its simulation/classifier driver. Initial selection across active human demes, simulation normalization using independent reference-neutral frequency moments, Euclidean distance and deterministic ties are explicit reconstructions. Native norm math is checked on each reference pool. Own-genome native-normalized empirical SNP P exports already exist separately; no new empirical hard/soft assignments are released by this evaluation.

Sources: [Zhao et al.2024](https://doi.org/10.1093/molbev/msae192), [pinned author implementation](https://github.com/ChenHuaLab/HaploSweep/tree/e3f492d06fb6a018a089c7caa53fd07f16d5b3f0), [Gravel et al.2011](https://doi.org/10.1073/pnas.1019276108). Methods: README.md; status: results/status.json; completed-cohort results are incrementally collected in results/, with case-level labels and native-normalization checks in runs/analyze_*/.
'''
    result='# HaploSweep independent SNP evaluation results\n\n'+f'{len(completed)}/{len(cohorts)} cohorts evaluated. Pending cohorts are not assigned performance estimates.\n\n'
    if completed:
        perf=pd.read_csv(H.ROOT/'results/performance.tsv',sep='\t')
        primary=perf[(perf.scope=='iHSL_p01_paper_HS_truth')&perf.truth.isin(['HARD','SOFT'])]
        result+='Significant SNPs, iHSL P<0.01: recall includes neutral calls, ambiguous votes and unavailable typing as errors.\n\n'
        result+=md(primary[['cohort','truth','n','correct','recall','recall_low','recall_high']])+'\n'
        text+='\nCompleted-cohort primary significant-SNP results:\n\n'+md(primary[['cohort','truth','n','recall','recall_low','recall_high']])+'\n'
        av=pd.read_csv(H.ROOT/'results/availability.tsv',sep='\t')
        result+='\nHeld-out availability (all retained test histories, including seed exclusions):\n\n'+md(av[av.role=='heldout'])+'\n'
        for i,c in completed:
            base=H.directory('analyze',i);p=pd.read_csv(base/'performance.tsv',sep='\t');a=pd.read_csv(base/'AUC.tsv',sep='\t')
            cm=pd.read_csv(base/'confusion.tsv',sep='\t');cm=cm[(cm.scope=='iHSL_p01_paper_HS_truth')&cm.truth.isin(['HARD','SOFT'])]
            matrix=cm.pivot(index='predicted',columns='truth',values='fraction').reset_index()
            details=f'# {c["name"]}: independent selected-SNP benchmark\n\n'+md(p[(p.scope=='iHSL_p01_paper_HS_truth')&p.truth.isin(['HARD','SOFT'])])
            details+='\nConfusion fractions, true type in columns; all significant truth SNPs remain in each denominator:\n\n'+md(matrix)
            details+='\nFinite-score ROC/AUC (not all-attempted recovery):\n\n'+md(a)
            (base/'RESULTS.md').write_text(details)
    else:result+='Reference/test simulations are running. No test accuracy is claimed yet.\n'
    result+='\nThe published Fig.5 diagonal recalls are CHB soft0.8813/hard0.9682; CEU soft0.9195/hard0.9773; YRI soft0.9742/hard0.9917. Compare the corresponding significant-SNP scope and coverage, not whole-window recovery. The unreported driver choices above limit a bit-for-bit reproduction claim.\n'
    (H.ROOT/'RESULTS.md').write_text(result)
    update_notes(text)
    H.write(statefile,dict(state=state,cohorts_completed=len(completed),cohorts_total=len(cohorts),time=time.time()))

def compare(i):
    H.verify();verify_report();progress(force=True)
    cohorts=H.read(H.ROOT/'design/cohorts.json')
    assert all(H.done('analyze',j) for j in range(1,len(cohorts)+1))
    # Save an exact table of the author Fig.5 comparator. No tuning uses it.
    author=pd.DataFrame([dict(population=p,truth=t,recall=v) for p,values in
        [('CHB',[.9682,.8813]),('CEU',[.9773,.9195]),('YRI',[.9917,.9742])]
        for t,v in zip(['HARD','SOFT'],values)])
    author.to_csv(H.ROOT/'results/published_Fig5_comparator.tsv',sep='\t',index=False)
    # Paper Fig.S17 sensitivity: each population retains its own normalized
    # features; only the population supplying the type references is changed.
    from analyze import votes,summarize
    lookup={c['name']:j for j,c in enumerate(cohorts,1)}
    for source,target in [('paper_Gravel_CHB_n206','paper_Gravel_CEU_n198'),
                          ('paper_Gravel_CEU_n198','paper_Gravel_CHB_n206')]:
        reference=pd.read_csv(H.directory('analyze',lookup[source])/'reference_SNP_scores.tsv.gz',sep='\t')
        test=pd.read_csv(H.directory('analyze',lookup[target])/'heldout_SNP_predictions.tsv.gz',sep='\t')
        overlap=test.seed.isin(set(reference.seed))
        folder=H.ROOT/'results'/('transfer_'+source+'_to_'+target);folder.mkdir(exist_ok=True)
        test[overlap].to_csv(folder/'additional_seed_exclusions.tsv',sep='\t',index=False)
        test=votes(reference,test[~overlap])
        test.to_csv(folder/'heldout_SNP_predictions.tsv.gz',sep='\t',index=False)
        for table,rows in summarize(test).items():
            pd.DataFrame(rows).assign(reference_cohort=source,test_cohort=target).to_csv(folder/(table+'.tsv'),sep='\t',index=False)
    H.write(H.directory('compare',i)/'completion.json',dict(state='complete',time=time.time(),cohorts=len(cohorts),
        independent_heldout_tests=True,no_empirical_type_deployment=True,
        reconstruction_limits_explicit=True,all_attempted_and_conditional_metrics_separate=True))
