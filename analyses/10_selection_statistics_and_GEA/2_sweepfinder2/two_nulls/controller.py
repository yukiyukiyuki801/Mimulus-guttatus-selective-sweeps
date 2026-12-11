"""Durable two-null SweepFinder2 calibration with same-case resource recovery."""
from pathlib import Path
import fcntl
import json
import os
import sys
import time
sys.path.insert(0,str(Path(__file__).resolve().parent))
import pandas as pd
import resource_helpers as H

R,B=H.ROOT,H.B
GROUPS=['north_anc_node672','north_der_node968','coast_anc_node997',
        'coast_der_node1057','south_anc_node1145_noSCH','south_der_node1194']


def worker(i):
    from neutral import batch
    batch(i)


def fixture_stage(i):
    from fixtures import main
    main()
    out=H.directory('fixture_stage',i);out.mkdir(parents=True,exist_ok=True)
    H.write(out/'completion.json',dict(state='complete',QA=str(R/'results/construction_QA.json')))


def fixture_structure(i):
    from fixtures import main
    main(structure_only=True)
    out=H.directory('fixture_structure',i);out.mkdir(parents=True,exist_ok=True)
    H.write(out/'completion.json',dict(state='complete',QA=str(R/'results/structure_construction_QA.json')))


def group_report(i):
    from report import group_report as run
    run(i)


def structure_report(i):
    from report import group_report as run
    run(i,backgrounds=['slim_structure'],stage='structure_report')


def pair_report(i):
    from report import pair_report as run
    run(i)


def b_ready(unit):
    p=Path(unit['structured_path']);s=p/'status.json'
    genotypes=p/'genotypes_full.npz'
    if genotypes.exists() and ((s.exists() and H.read(s).get('state')=='complete') or (p/'sampled_biological_ancestry.trees').exists()):return True
    return (p/'accepted.trees').exists() and (p/'forward_complete.json').exists() and (p/'parameters.json').exists()


def tick():
    H.verify();cases=H.read(R/'design/cases.json');units=H.read(R/'design/units.json')
    for i,g in enumerate(GROUPS,1):
        own=[c for c in cases if c['group']==g and c['background']=='slim_structure']
        if all(H.done('worker',c['id']) for c in own):H.ensure('structure_report',[i])
    if all(H.done('structure_report',i) for i in range(1,7)):
        for filename in ['thresholds_and_heldout_FPR.tsv','empirical_signal_summary.tsv']:
            pd.concat([pd.read_csv(H.directory('structure_report',i)/filename,sep='\t') for i in range(1,7)],ignore_index=True).to_csv(R/'results'/('structured_'+filename),sep='\t',index=False)
    H.ensure('fixture_stage',[1])
    H.ensure('fixture_structure',[1])
    if not H.done('fixture_stage',1):
        ready=[c['id'] for c in cases if c['background']=='slim_structure' and all(b_ready(units[i-1]) for i in c['unit_ids'])]
        if H.done('fixture_structure',1):H.ensure('worker',ready)
        H.write(R/'results/status.json',dict(time=time.time(),stage='native_and_observation_preflight',
                fixture_complete=False,structure_fixture_complete=H.done('fixture_structure',1),
                batches_total=len(cases),batches_complete=sum(H.done('worker',c['id']) for c in cases)))
        return False
    ready=[c['id'] for c in cases if c['background']=='discoal' or all(b_ready(units[i-1]) for i in c['unit_ids'])]
    H.ensure('worker',ready)
    for i,g in enumerate(GROUPS,1):
        own=[c for c in cases if c['group']==g]
        if all(H.done('worker',c['id']) for c in own):H.ensure('group_report',[i])
    for i,pair in enumerate(['north','coast','south'],1):
        group_ids=[j for j,g in enumerate(GROUPS,1) if g.startswith(pair+'_')]
        if all(H.done('group_report',j) for j in group_ids):H.ensure('pair_report',[i])
    progress=dict(time=time.time(),batches_complete=sum(H.done('worker',c['id']) for c in cases),batches_total=len(cases),
        batches_input_ready=len(ready),groups_complete=sum(H.done('group_report',i) for i in range(1,7)),
        pairs_complete=sum(H.done('pair_report',i) for i in range(1,4)))
    H.write(R/'results/status.json',progress)
    if progress['groups_complete']==6 and progress['pairs_complete']==3:
        for filename in ['thresholds_and_heldout_FPR.tsv','null_availability.tsv','empirical_signal_summary.tsv']:
            pd.concat([pd.read_csv(H.directory('group_report',i)/filename,sep='\t') for i in range(1,7)],ignore_index=True).to_csv(R/'results'/filename,sep='\t',index=False)
        pd.concat([pd.read_csv(H.directory('pair_report',i)/'derived_ancestral_comparison.tsv',sep='\t') for i in range(1,4)],ignore_index=True).to_csv(R/'results/derived_ancestral_comparison.tsv',sep='\t',index=False)
        H.write(R/'results/completion.json',dict(state='complete',**progress,scope='Separateconditionaldiscoalandstructurednulls;notgenomeFDR'))
        text='\n\n### SweepFinder2 two-null neutral recalibration complete\n\nThe requested diPloSHIC/discoal versus structuredSLiM neutral comparison completed in `selection_scans/sweepfinder2_two_nulls_20261120/`. Each group/background retains500neutral contexts,with400reference/100heldout roles; all unassessable cases remain reported. Original empirical CLR is reused with unchanged80%-called inputs,own-groupSFS,and550kbcontext/2kbgrid. Point-score thresholds and50kbmaximum thresholds are separate. `results/thresholds_and_heldout_FPR.tsv` contains1%/5%thresholds,2000-family-bootstrap uncertainty and heldoutFPR; `derived_ancestral_comparison.tsv` contains paired1Mb-block contrasts. The output is conditional on the working histories and observation model,not calibrated genomeFDR or true sweep prevalence. Interpret the actual A/B difference,not the expected biological direction.\n'
        for name in ['39_SweepFinder2_six_group_scan_plan.md','43_hardsoft_colonization_hypotheses.md','20_current_chapter_results_summary.md']:
            p=B/name
            if text not in p.read_text():
                with p.open('a') as f:f.write(text)
        return True
    return False


def main():
    stage=sys.argv[1]
    if stage=='launch':
        tick();print('Monitor',H.launch_monitor());return
    if stage=='monitor':
        started=time.time()
        successor=None
        while not H.stopped():
            try:
                with (R/'design/controller.lock').open('a') as handle:
                    fcntl.flock(handle,fcntl.LOCK_EX)
                    if tick():return
                    if successor is None and os.environ.get('SLURM_JOB_ID'):
                        successor=H.launch_monitor(after=os.environ['SLURM_JOB_ID'])
            except Exception as exc:
                H.write(R/'results/monitor_error.json',dict(time=time.time(),error=repr(exc)));print(repr(exc),flush=True)
            if time.time()-started>22*3600:
                print('Queued successor monitor',successor);return
            time.sleep(60)
        return
    globals()[stage](int(sys.argv[2]))


if __name__=='__main__':main()
