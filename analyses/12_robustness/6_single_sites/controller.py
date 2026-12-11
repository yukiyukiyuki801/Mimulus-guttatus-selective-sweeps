import ast
import fcntl
from pathlib import Path
import os
import sys
import time
sys.path.insert(0,str(Path(__file__).resolve().parent))
import resource_helpers as H


def fixture(i):
    from pooling import INPUT,OLD,META,membership,checked
    import numpy as np
    import pandas as pd
    models=H.read(H.ROOT/'design/models.json');parity=[]
    for group,info in models.items():
        a=H.read(checked(INPUT/group/'design/group_profile.json'))['sample_names']
        b=H.read(checked(H.B/'selection_scans/diploshic_sliding50kb_step10kb_20261121/inputs/groups'/group/'design/group_profile.json'))['sample_names']
        assert a==b
        old=ast.parse((INPUT/group/'software/941_diploshic_literature_features.py').read_text());new=ast.parse(Path(info['feature_source']).read_text())
        for name in ['filter_observations','raw_subwindows','normalize','vector']:
            x=next(n for n in old.body if isinstance(n,ast.FunctionDef) and n.name==name);y=next(n for n in new.body if isinstance(n,ast.FunctionDef) and n.name==name)
            assert ast.dump(x)==ast.dump(y),(group,name)
        meta=pd.read_csv(checked(META)).set_index('BAM').loc[a]
        names,sets,_=membership(group,'local_site',1)
        files=list((OLD/'work/local_site').glob(group+'.Chr_*.npz'))
        assert len(files)==(14 if sets else 0),(group,'Missing source site features')
        parity.append(dict(group=group,diploids=len(a),sample_order_exact=True,feature_functions_AST_exact=True,
            eligible_site_subsets=sum(k.startswith('site_') for k in sets),maximum_individual_PopID_sample=int(meta.PopID.value_counts().max())))
    H.table(H.ROOT/'results/construction_QA.tsv',parity)
    assert H.failure_reason('FAILED','RuntimeError: time_budget\nKilled -9')=='time'
    assert H.failure_reason('OUT_OF_MEMORY','')=='memory'
    assert H.failure_reason('PREEMPTED','')=='preemption_or_node'
    assert H.failure_reason('FAILED','ValueError: broken data') is None
    H.write(H.directory('fixture',i)/'completion.json',dict(state='pass',source_membership_and_feature_parity=True))


def local(i):
    from pooling import local as run
    run(i)


def range_predict(i):
    from pooling import range_predict as run
    run(i)


def compare(i):
    from report import run
    run()


def tick():
    H.verify();H.ensure('fixture',[1])
    if H.done('fixture',1):H.ensure('local',list(range(1,13)));H.ensure('range_predict',list(range(1,85)))
    status=dict(state='running',time=time.time(),local_completed=sum(H.done('local',i) for i in range(1,13)),local_total=12,
        range_completed=sum(H.done('range_predict',i) for i in range(1,85)),range_total=84)
    H.write(H.ROOT/'results/status.json',status)
    if status['local_completed']==12 and status['range_completed']==84:H.ensure('compare',[1])
    if H.done('compare',1):H.write(H.ROOT/'results/completion.json',dict(status,state='complete'));H.write(H.ROOT/'results/status.json',dict(status,state='complete'));return True
    return False


def main():
    mode=sys.argv[1]
    if mode=='launch':
        with (H.ROOT/'design/controller.lock').open('a') as lock:fcntl.flock(lock,fcntl.LOCK_EX);tick()
        print('Monitor',H.launch_monitor());return
    if mode=='monitor':
        start=time.time();successor=None
        while not H.stopped():
            with (H.ROOT/'design/controller.lock').open('a') as lock:
                fcntl.flock(lock,fcntl.LOCK_EX)
                try:
                    if tick():return
                    if successor is None and os.environ.get('SLURM_JOB_ID'):successor=H.launch_monitor(after=os.environ['SLURM_JOB_ID'])
                except Exception as e:H.write(H.ROOT/'results/monitor_attention.json',dict(error=repr(e),time=time.time()))
            if time.time()-start>22*3600:return
            time.sleep(60)
        return
    if H.stopped():raise RuntimeError('User stopped')
    i=int(sys.argv[2]);out=H.directory(mode,i);out.mkdir(parents=True,exist_ok=True)
    with (out/'writer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if not H.done(mode,i):globals()[mode](i)


if __name__=='__main__':main()
