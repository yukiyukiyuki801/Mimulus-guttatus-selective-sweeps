"""Run all common-cutoff tests and downstream applications automatically."""
import fcntl
import os
from pathlib import Path
import sys
import time
sys.path.insert(0,str(Path(__file__).resolve().parent))
import resource_helpers as H


def fixture(i):
    import numpy as np
    from threshold_core import cnn_labels,h12_labels,metric_curve_choice
    p=np.array([[.46,.01,.45,.04,.04],[.92,.01,.01,.03,.03],[.01,.01,.92,.03,.03]])
    assert list(cnn_labels(p,3,3))==['ambiguous','hard','soft']
    near=dict(good=np.array([True,True,True]),hard=np.array([10,1,0]),soft=np.array([20,0,0]),Nhard=100,Nsoft=200)
    assert list(h12_labels(np.array([.9,.9,.9]),near,.1,3,3))==['ambiguous','hard','unsupported']
    assert list(h12_labels(np.array([.9,.9,.9]),near,.1,3,3,10))==['ambiguous','unsupported','unsupported']
    assert list(h12_labels(np.array([.9,.9,.9]),near,float('inf'),3,3))==['unassessable']*3
    rows=[]
    for cutoff,values in [(3,[.8,.2]),(10,[.6,.6])]:
        for v in values:rows.append(dict(cutoff=cutoff,F1=v,recall=v,precision=v,accepted=10))
    chosen,_=metric_curve_choice(rows,[3,10]);assert chosen['cutoff']==10
    assert H.failure_reason('FAILED','RuntimeError: time_budget\nKilled -9')=='time'
    assert H.failure_reason('OUT_OF_MEMORY','')=='memory'
    assert H.failure_reason('PREEMPTED','')=='preemption_or_node'
    assert H.failure_reason('FAILED','ValueError: invalid input') is None
    out=H.directory('fixture',i);out.mkdir(parents=True,exist_ok=True)
    H.write(out/'completion.json',dict(state='complete',unequal_reference_weighting_verified=True,
        zero_cell_and_neighbor_support_verified=True,macro_not_pooled_selection_verified=True,
        ambiguous_CNN_example_verified=True,recovery_fixtures_pass=True))


def cnn(i):
    from cnn_audit import run
    run(i)


def worker(i):
    from h12_audit import run
    run(i)


def select(i):
    from select_thresholds import run
    run(i)


def deploy_cnn(i):
    from deploy import cnn as run
    run(i)


def deploy_h12(i):
    from deploy import h12 as run
    run(i)


def compare(i):
    import pandas as pd
    for stage,total,names in [('deploy_cnn',6,['region_summary','region_records']),
                              ('deploy_h12',12,['peak_summary','window_summary'])]:
        for name in names:
            d=pd.concat([pd.read_csv(H.directory(stage,j)/(name+'.tsv'),sep='\t') for j in range(1,total+1)],ignore_index=True)
            d.to_csv(H.ROOT/'results'/f'{stage}_{name}.tsv',sep='\t',index=False)
    from documentation import update
    update('complete')
    out=H.directory('compare',i);out.mkdir(parents=True,exist_ok=True)
    H.write(out/'completion.json',dict(state='complete'))


def tick():
    H.verify();R=H.ROOT
    H.ensure('fixture',[1])
    if H.done('fixture',1):
        H.ensure('cnn',list(range(1,7)));H.ensure('worker',[c['id'] for c in H.cases()])
    if all(H.done('cnn',i) for i in range(1,7)):H.ensure('select',[1])
    if all(H.done('worker',c['id']) for c in H.cases()):H.ensure('select',[2])
    if H.done('select',1):H.ensure('deploy_cnn',list(range(1,7)))
    if H.done('select',2):H.ensure('deploy_h12',list(range(1,13)))
    status=dict(state='running',time=time.time(),CNN_groups_tested=sum(H.done('cnn',i) for i in range(1,7)),
        H12_cases_tested=sum(H.done('worker',c['id']) for c in H.cases()),H12_cases_total=66,
        shared_rules_selected=sum(H.done('select',i) for i in [1,2]),
        CNN_groups_applied=sum(H.done('deploy_cnn',i) for i in range(1,7)),
        H12_group_backgrounds_applied=sum(H.done('deploy_h12',i) for i in range(1,13)))
    H.write(R/'results/status.json',status)
    if status['CNN_groups_applied']==6 and status['H12_group_backgrounds_applied']==12:H.ensure('compare',[1])
    if H.done('compare',1):
        H.write(R/'results/completion.json',dict(status,state='complete'));H.write(R/'results/status.json',dict(status,state='complete'));return True
    return False


def main():
    mode=sys.argv[1];R=H.ROOT
    if mode=='launch':
        with (R/'design/controller.lock').open('a') as lock:fcntl.flock(lock,fcntl.LOCK_EX);tick()
        print('Monitor',H.launch_monitor(),flush=True);return
    if mode=='monitor':
        start=time.time();successor=None
        while not H.stopped():
            with (R/'design/controller.lock').open('a') as lock:
                fcntl.flock(lock,fcntl.LOCK_EX)
                try:
                    if tick():return
                    if successor is None and os.environ.get('SLURM_JOB_ID'):successor=H.launch_monitor(after=os.environ['SLURM_JOB_ID'])
                except Exception as e:H.write(R/'results/monitor_attention.json',dict(error=repr(e),time=time.time()))
            if time.time()-start>22*3600:return
            time.sleep(60)
        return
    if H.stopped():raise RuntimeError('User stopped')
    i=int(sys.argv[2]);out=H.directory(mode,i);out.mkdir(parents=True,exist_ok=True)
    with (out/'writer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if not H.done(mode,i):globals()[mode](i)


if __name__=='__main__':main()
