from pathlib import Path
import fcntl,json,os,sys,time,traceback
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'software'))
import resource_helpers as h

def gate():
    rows=[h.read(h.directory('check',i)/'completion.json') for i in [1,14]]
    good=all(r['state']=='bounded_check_complete' and r['counters'].get('invariant_records_retained',0)>0 and r['source_unchanged'] for r in rows)
    import pandas as pd
    qc=pd.read_csv(ROOT.parents[1]/'selection_scans/window_size_qc_25_50kb_20261108/results/group_window_counts.tsv.gz',sep='\t')
    parts=[pd.read_csv(h.directory('check',i)/'group_stats_25kb.tsv.gz',sep='\t') for i in [1,14]]
    actual=pd.concat(parts,ignore_index=True);reference=qc[qc.window_bp_nominal==25000][['chrom','start0','group','segregating_sites_ge50pct']]
    compare=actual.merge(reference,on=['chrom','start0','group'],how='left',validate='one_to_one',suffixes=('_new','_priorQC'))
    compare['segregating_SNP_delta']=compare.segregating_sites_ge50pct_new-compare.segregating_sites_ge50pct_priorQC
    compare.to_csv(ROOT/'results/preflight_SNP_count_comparison.tsv',sep='\t',index=False,na_rep='NA')
    parity=bool((compare.segregating_SNP_delta==0).all())
    #Duplicate observed calls can legitimately add/resolve genotype information.
    #Any changed count receives an explicit review before genomewide expansion.
    reviewed=(ROOT/'design/duplicate_observation_count_review.json').exists() and h.read(ROOT/'design/duplicate_observation_count_review.json').get('passed',False)
    good=good and (parity or reviewed)
    h.write(ROOT/'results/input_preflight.json',dict(passed=good,cases=rows,SNP_count_exactly_matches_variant_QC=parity,
        changed_group_windows=int((compare.segregating_SNP_delta!=0).sum()),duplicate_call_effect_reviewed=reviewed,
        interpretation='actual source genotype/invariant handling checked; every production window retains its own observed-denominator diagnostics',time=time.time()))
    return good

def progress():
    return dict(state='running',heartbeat=time.time(),monitor_job=os.environ.get('SLURM_JOB_ID'),
        chromosome_cases=14,chromosomes_complete=sum(h.done('chrom',i) for i in range(1,15)),
        completed_windows=sum(len(list(h.directory('chrom',i).glob('window_*.json'))) for i in range(1,15)),
        window_bp=25000,min_mask_callable_fraction=.30,genomewide_stats_recomputed_from_observed_all_sites=True,
        GEA_complete=h.done('gea',1))

def monitor():
    h.verify()
    with (ROOT/'design/monitor.lock').open('a') as f:
        try:fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:return
        start=time.monotonic()
        while not h.stopped():
            try:
                assert h.read(ROOT/'design/estimator_fixture_checks.json')['passed']
                check=h.ensure('check',[1,14])
                if check and gate():
                    complete=h.ensure('chrom',list(range(1,15)))
                    gea=h.ensure('gea',[1])
                    if complete and gea:h.ensure('report',[1])
                elif check:h.write(ROOT/'results/INPUT_REVIEW_REQUIRED.json',dict(reason='preflight',time=time.time()))
                h.write(ROOT/'results/status.json',progress())
                if (ROOT/'results/completion.json').exists():return
            except Exception as e:h.append(ROOT/'results/monitor_errors.jsonl',dict(error=repr(e),traceback=traceback.format_exc(),time=time.time()))
            if time.monotonic()-start>21*3600:h.launch_monitor(os.environ.get('SLURM_JOB_ID'));return
            time.sleep(45)

if __name__=='__main__':
    if h.stopped():print('USER_STOPPED');sys.exit(0)
    stage=sys.argv[1]
    if stage=='launch':
        h.verify();assert h.read(ROOT/'design/estimator_fixture_checks.json')['passed'];h.ensure('check',[1,14]);print('monitor',h.launch_monitor())
    elif stage=='monitor':monitor()
    elif stage in ('chrom','check'):
        import calculate
        i=int(sys.argv[2]);calculate.run(i,stop=500000 if stage=='check' else None,output=h.directory(stage,i))
    elif stage=='gea':
        import gea
        gea.main()
    elif stage=='report':
        import report
        report.main()
    else:raise ValueError(stage)
