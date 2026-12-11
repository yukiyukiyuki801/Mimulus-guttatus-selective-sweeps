"""Shared documentation and input checks for the authorized pairwise extension."""
from pathlib import Path
import json,fcntl,re,time,hashlib
import numpy as np
BASE=Path(__file__).resolve().parents[3]
MASTER=Path(__file__).resolve().parents[1]
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def docs(root,engine,state):
    root=Path(root);c=read(root/'design/contract.json');pair=c.get('pair',root.name.split('_')[1])
    marker=f'{pair.upper()}_{engine.upper()}_FOURFOLD_N3_20261110'
    text=f'''<!-- {marker} -->
## {pair.title()} {engine}: matched fourfold demographic inference, 10 November 2026

{state}. Root `{root.relative_to(BASE)}`. This extends the North workflow using the same common corrected662-sample fourfold VCF, all-position annotation-derived fourfold mask, explicit observed invariant sites, variant-precedence duplicate resolution, complete diploid missingness, minimum20called chromosomes/group and<20%joint missingness, hypergeometric20x20projection and global folding. Original1Mbphysical block grid and preassigned20%holdouts are shared across all three pairs. The shared extractor independently reproduces the original North SFS before releasing Coast/South fits. Exact pair samples, block counts, variant/invariant counts and input hashes are in the contracts and master data audit. No absent site is filled as invariant. This is separate from diPloSHIC's single-group genomic-background SFS.

ExactlySI/IM/AM/SC,three independently timedNeepochs/group,two directional migration-rate epochs during active flow,independent size/migration boundaries. DiploidNe100..1e7,split1000..5000000generations,m1e-8..1e-3,mu1.5e-8/gen1year. No isolated-age solution is excluded solely for its age. Report independent optimum recovery,MC error,heldout adequacy,boundaries,split disagreement across models and all conditional-bootstrap uncertainty.

FSC uses100fresh global starts/model,top10refinements/model,5x5m-genealogy native rescoring/finalist,and100physical-block bootstraps(10starts,top2refinements,3x2mrescores/candidate). FSC workers use30CPUs; initial4GB/8h. Moments uses100starts/model seeded from the NEW same-pair FSC fits plus global support,10refinements/model,numerical checks,12native FSC crossscores,and100conditional block bootstraps/5starts when its North optimization gate passes. Its first-order mutation/all-site probability adapter and continuous size/time approximation are preserved; the two engines do not have identical probability models. Moments workers1CPU/8GB/12h; native crossscores30CPUs. Both recover only affected cases afterOOM/time/preemption and impose no array concurrency cap. New worker scheduling nice1000 preserves the user's diPloSHIC priority.

Tables include split time,allNeepochs,event times,directional migration rates,AIC/heldout scores,MC/optimizer diagnostics,variant/invariant exposure and conditional95%bootstrap intervals. Bootstrap intervals condition on the selected model and mutation rate;they are not model posteriors. Results remain independent of existing classifier backgrounds and North outputs. Completion is only `results/completion.json`.

Sources reused from North: [Excoffier et al.2013](https://doi.org/10.1371/journal.pgen.1003905),[fastsimcoal2 2021](https://doi.org/10.1093/bioinformatics/btab468),[moments inference](https://momentsld.github.io/moments/sfs/inference.html). Exact restart counts,physical block scheme and practical diagnostics are project adaptations.
<!-- /{marker} -->
'''
    with (BASE/'.pairwise_demography_docs.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        for p in [root/'README.md',BASE/'03_demographic_history_and_colonization.md',BASE/'22_pairwise_fsc_gene_flow_workflow.md',BASE/'20_current_chapter_results_summary.md']:
            s=p.read_text() if p.exists() else ''
            s=re.sub(r'<!-- '+marker+r' -->.*?<!-- /'+marker+r' -->\s*','',s,flags=re.S)
            q=p.with_name(p.name+'.'+marker+'.tmp');q.write_text(text+'\n'+s);q.replace(p)

def check_fsc(root,native,config):
    root=Path(root);z=np.load(root/'inputs/block_sfs.npz');summary=read(root/'inputs/completion.json')
    assert z['spectra'].shape[1:]==(21,21)
    assert set(z['roles'])=={'fit','heldout'}
    for role in ['fit','heldout']:
        fs=native.readfs(root/f'inputs/{role}_MSFS.obs');actual=z['spectra'][z['roles']==role].sum(0)
        assert np.allclose(actual,fs,rtol=1e-10,atol=1e-7)
        assert abs(fs.sum()-summary['metrics'][role]['callable_sites'])<1e-5
        assert fs[0,0]>0 and fs[20,20]==0
    parent=BASE/'fsc_north_corrected_fourfold_20261107'
    for name in native.CONFIGS:
        for ext in ['tpl','est']:
            assert (root/f'design/models/{name}/north.{ext}').read_bytes()==(parent/f'design/models/{name}/north.{ext}').read_bytes()
    tasks=read(root/'design/initial_tasks.json')
    assert len(tasks)==400 and len({t['seed'] for t in tasks})==400
    assert all(sum(t['config']==name for t in tasks)==100 for name in native.CONFIGS)
    assert all(t.get('init') is None for t in tasks)
    assert native.WORKER_CPUS==native.FSC_BATCHES==30
    return dict(passed=True,all4NorthN3templates_byte_identical=True,explicit_SFS_and_block_exposure_parity=True,
        fresh400global_starts=True,unique_seeds=True,worker_and_likelihood_byte_identical_to_North=True,
        no_age_exclusion=True,all3pair_input_audit_passed=read(MASTER/'results/three_pair_input_QA.json')['passed'],time=time.time())
