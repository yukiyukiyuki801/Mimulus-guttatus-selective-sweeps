from pathlib import Path
import json, tempfile, subprocess, time
import numpy as np
import resource_helpers as H
import simulate as S

def validate(i):
    c=S.cohort('paper_equilibrium_n50');checks=[]
    with tempfile.TemporaryDirectory(prefix='HaploSweep_founder_gate_') as tmp:
        root=Path(tmp)
        for seed in [123,124,194738]:
            d=dict(seed=seed,mu=2.5e-8,r=1.25e-8,s=.01,alpha=200.,onset=500.,f0=.03)
            cmd=S.command(c,'SOFT',d)
            baseline=cmd.copy();j=baseline.index('-oCL');del baseline[j:j+2]
            p,_=S.execute(baseline,root,'baseline');raw=p.read_text()
            p,_=S.execute(cmd,root,'observer');observed=p.read_text()
            remove=lambda t:[s for s in t.splitlines() if s and not s.startswith('FOCAL_FOUNDER_') and not s.startswith('msms') and not s.startswith('seed')]
            # Command echo contains added oCL; the numerical body must be equal.
            body=lambda t:t[t.index('//'):]
            assert remove(body(raw))==remove(body(observed)),'Observer changed simulated output'
            pos,hp,ix,count=S.parse(p,c['n'],'SOFT')
            native=next(int(s.split(':')[1]) for s in observed.splitlines() if s.startswith('OriginCount:'))
            checks.append(dict(seed=seed,sample_frequency=float(hp[ix].mean()),sampled_founders=count,native_origin_count=native,genotype_and_trajectory_parity=True))
    gate=H.read(H.ROOT/'design/founder_label_gate.json')
    gate.update(state='pass',time=time.time(),checks=checks,
                measurement='Exact represented sampled origins from native MultiOriginMutation bitsets; read-only observer, no RNG or genotype modification',
                completed_case_reuse='Neutral unchanged; previously accepted selection cases regenerated at same seed for label audit, originals retained in SQLite founder_audit table')
    H.write(H.ROOT/'design/founder_label_gate.json',gate)
    H.write(H.directory('founder',i)/'completion.json',gate)
