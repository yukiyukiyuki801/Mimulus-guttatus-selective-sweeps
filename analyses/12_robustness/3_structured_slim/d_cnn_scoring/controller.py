"""Wait for H123/G123, then frozen-CNN neutral hypothesis checks."""
from pathlib import Path
import fcntl,os,sys,time
sys.path.insert(0,str(Path(__file__).resolve().parent))
import resource_helpers as H
R=H.ROOT


def fixture(i):
    from fixtures import main
    main();p=H.directory('fixture',i);p.mkdir(parents=True,exist_ok=True);H.write(p/'completion.json',dict(state='complete'))


def worker(i):
    from analysis import worker as run
    run(i)


def analyze(i):
    from analysis import analyze as run
    run(i)


def compare(i):
    from analysis import compare as run
    run(i)


def tick():
    H.verify();contract=H.read(R/'design/contract.json');p=Path(contract['dependency'])
    if not p.exists() or H.read(p).get('state')!='complete':
        H.write(R/'results/status.json',dict(state='waiting_for_H123_G123_completion',time=time.time(),dependency=str(p)));return False
    H.ensure('fixture',[1]);cases=H.cases();groups=contract['groups']
    if H.done('fixture',1):H.ensure('worker',[c['id'] for c in cases])
    for j,g in enumerate(groups,1):
        if all(H.done('worker',c['id']) for c in cases if c['group']==g):H.ensure('analyze',[j])
    progress=dict(time=time.time(),stage='frozen_CNN_on_structured_neutral',feature_batches_complete=sum(H.done('worker',c['id']) for c in cases),
                  feature_batches_total=len(cases),groups_complete=sum(H.done('analyze',j) for j in range(1,7)),groups_total=6)
    H.write(R/'results/status.json',progress)
    if progress['groups_complete']==6:H.ensure('compare',[1])
    if not H.done('compare',1):return False
    if not(R/'results/completion.json').exists():
        H.write(R/'results/completion.json',dict(state='complete',**progress))
        text='\n\n<!-- DIPLOSHIC_STRUCTURED_NEUTRAL_COMPLETE_20261121 -->\n### Frozen diPloSHIC predictions of current structured-neutral SLiM histories complete\n\nAll six current own-group frozen CNNs were applied to500existing structured-neutral histories/group (3,000total) under the original production observation,132feature,imputation and normalization rules. No new classifier or simulations. Original300-neutral discoal model-selection predictions reproduce the saved five-class confusion exactly in every group. All five predicted classes, winning-support thresholds, full/empirical-callability/library-heldout scopes, Wilson MonteCarlo intervals and actual per-history probabilities are retained in `selection_scans/diploshic_structured_neutral_20261121/results/`. Read `primary_all_five_class_false_calls.tsv`, `false_call_rates.tsv` and `structured_neutral_predictions.tsv` for actual numerical findings. These are conditional neutral false-call rates,not empirical false-discovery proportions or true sweep corrections; background changes include Ne/local structure/selfing and some source conditions. Original classifiers, empirical calls and explicit stops remain unchanged.\n<!-- /DIPLOSHIC_STRUCTURED_NEUTRAL_COMPLETE_20261121 -->\n'
        for name in ['20_current_chapter_results_summary.md','43_hardsoft_colonization_hypotheses.md']:
            p=H.B/name
            if '<!-- DIPLOSHIC_STRUCTURED_NEUTRAL_COMPLETE_20261121 -->' not in p.read_text():
                with p.open('a') as f:f.write(text)
    return True


def main():
    stage=sys.argv[1]
    if stage=='launch':
        with (R/'design/controller.lock').open('a') as lock:fcntl.flock(lock,fcntl.LOCK_EX);tick()
        print('Monitor',H.launch_monitor());return
    if stage=='monitor':
        started=time.time();successor=None
        while not H.stopped():
            with (R/'design/controller.lock').open('a') as lock:
                fcntl.flock(lock,fcntl.LOCK_EX)
                try:
                    if tick():return
                    if successor is None and os.environ.get('SLURM_JOB_ID'):successor=H.launch_monitor(after=os.environ['SLURM_JOB_ID'])
                except Exception as e:H.write(R/'results/monitor_attention.json',dict(error=repr(e),time=time.time()))
            if time.time()-started>22*3600:return
            time.sleep(60)
        return
    if H.stopped():raise RuntimeError('Explicit user stop')
    i=int(sys.argv[2]);out=H.directory(stage,i);out.mkdir(parents=True,exist_ok=True)
    with (out/'writer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if not H.done(stage,i):globals()[stage](i)


if __name__=='__main__':main()
