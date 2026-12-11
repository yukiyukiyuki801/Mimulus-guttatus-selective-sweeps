#!/usr/bin/env python3
"""pipeline monitor with automatic resource recovery. Stages: features (140 tasks) -> predictions
(14 tasks) -> summary. A task is complete when its output file exists. Missing outputs of tasks no longer queued/running are resubmitted;
OOM doubles memory (24 -> 48 -> 96 -> 192 GB), TIMEOUT doubles time (6 -> 12 -> 24 -> 48 h); other failures retried once with the same
resources, then held in results/monitor_attention.json. Partitions day,ycga,scavenge (account coughlan); never priority.
Respects design/USER_STOPPED.json. Run inside software/monitor.sbatch (renews itself)."""
import json, os, subprocess, time, glob
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208'
ST = f'{R}/results/monitor_state.json'
st = json.load(open(ST)) if os.path.exists(ST) else {}
def sh(c): return subprocess.run(c, shell=True, capture_output=True, text=True).stdout
def save(): json.dump(st, open(ST, 'w'), indent=1)
STAGES = {
  'feat': dict(script='s2_array.sbatch', ids=list(range(140)), out=lambda i: f'{R}/work/feat/Chr_{i // 10 + 1:02d}.c{i % 10:02d}.npz', mem=24, hrs=6),
  'pred': dict(script='s3_array.sbatch', ids=list(range(1, 15)), out=lambda i: f'{R}/work/pred_Chr_{i:02d}.tsv.gz', mem=24, hrs=6),
  'sum': dict(script='s4_summary.sbatch', ids=[0], out=lambda i: f'{R}/results/summary_done', mem=48, hrs=4)}
def active_tasks(stage):
    """array task ids of this stage that are pending/running"""
    act = set()
    for j in st.get(stage, {}).get('jobs', []):
        for l in sh(f'squeue -h -j {j} -r -o "%i %T" 2>/dev/null').split('\n'):
            if l.strip():
                jid = l.split()[0]; act.add(int(jid.split('_')[1]) if '_' in jid else 0)
    return act
def fail_reason(stage, i):
    for j in reversed(st.get(stage, {}).get('jobs', [])):
        jid = f'{j}_{i}' if stage != 'sum' else str(j)
        o = sh(f'sacct -n -X -j {jid} -o State%20').split()
        if o: return o[-1]
    return None
def submit(stage, ids, mem, hrs):
    S = STAGES[stage]; arr = '' if stage == 'sum' else f'--array={",".join(map(str, ids))}'
    o = sh(f'sbatch --parsable {arr} --mem={mem}G --time={hrs}:00:00 {R}/software/{S["script"]}').strip()
    st.setdefault(stage, {}).setdefault('jobs', []).append(o.split(';')[0]); save(); return o
while True:
    if os.path.exists(f'{R}/design/USER_STOPPED.json'): break
    done_all = True
    for stage in ['feat', 'pred', 'sum']:
        S = STAGES[stage]; s = st.setdefault(stage, {}); s.setdefault('res', {})
        missing = [i for i in S['ids'] if not os.path.exists(S['out'](i))]
        if not missing: s['complete'] = True; save(); continue
        done_all = False
        act = active_tasks(stage)
        todo = [i for i in missing if i not in act]
        if not s.get('jobs'):
            submit(stage, todo, S['mem'], S['hrs']); break
        att = {}; groups = {}
        for i in todo:
            r = s['res'].get(str(i), dict(mem=S['mem'], hrs=S['hrs'], tries=0))
            reason = fail_reason(stage, i) or 'UNKNOWN'
            if reason.startswith('OUT_OF_ME'): r['mem'] *= 2
            elif reason.startswith('TIMEOUT'): r['hrs'] *= 2
            elif reason.startswith(('PREEMPT', 'NODE_FAIL', 'CANCELLED')): pass
            else: r['tries'] += 1
            if r['tries'] > 2 or r['mem'] > 192 or r['hrs'] > 48: att[i] = reason; continue
            s['res'][str(i)] = r; groups.setdefault((r['mem'], r['hrs']), []).append(i)
        for (m, h), ids in groups.items(): submit(stage, ids, m, h)
        if att: json.dump({stage: att}, open(f'{R}/results/monitor_attention.json', 'w'), indent=1)
        break   # stages run in order
    save()
    if done_all: json.dump(dict(status='complete'), open(f'{R}/results/pipeline_completion.json', 'w')); break
    time.sleep(120)
