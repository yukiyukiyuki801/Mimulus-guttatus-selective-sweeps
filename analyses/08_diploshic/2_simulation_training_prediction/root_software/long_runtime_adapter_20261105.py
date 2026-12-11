"""Scheduling-only adapter: one fresh replicate per long allocation."""
import inspect,json,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

def policy():return json.loads((ROOT/'design/long_runtime_policy.json').read_text())

def resource_plan(timeout,mem):
 p=policy();hours=math.ceil(int(timeout)/3600)+1
 partitions=[name for name,c in p['partitions'].items() if hours<=c['max_hours'] and mem<=c['max_node_mem_GB']]
 if not partitions:raise ValueError(f'Noallowedlongpartitionfortimeout={timeout},memory={mem}G')
 return dict(partitions=','.join(partitions),hours=hours,replicate_limit=1)

def next_timeout(current,mem):
 for value in policy()['per_history_timeout_ladder_seconds']:
  if value<=current:continue
  try:resource_plan(value,mem)
  except ValueError:continue
  return value
 return None

def install(reference):
 """Change job turnover only; retain exact original replicate/feature code."""
 source=inspect.getsource(reference.simulate)
 needle='    rows = []\n    for k in '
 assert source.count(needle)==1
 source=source.replace(needle,'    rows = []\n    fresh_started = 0\n    fresh_limit = int(os.environ.get("DSHIC_MAX_NEW_REPLICATES", "0"))\n    for k in ',1)
 needle='            rows.append(saved[k]); continue\n        offset = '
 replacement='''            rows.append(saved[k]); continue
        if fresh_limit and fresh_started>=fresh_limit:
            durable=dict(saved);durable.update({a['replicate']:a for a in rows})
            kept=[durable[j] for j in sorted(durable)]
            write(complete,dict(state='incomplete',task=t,rows=kept))
            if rows and rows[-1]['state']=='complete':
                write(d/'chunk_turnover.json',dict(state='completed_replicate_turnover',time=time.time(),completed_replicates=sum(a['state']=='complete' for a in kept),one_fresh_replicate_per_allocation=True,parameters_and_seeds_unchanged=True))
            return
        fresh_started+=1
        offset = '''
 assert source.count(needle)==1
 source=source.replace(needle,replacement,1)
 exec(compile(source,str(Path(__file__)), 'exec'),reference.__dict__)
 return reference
