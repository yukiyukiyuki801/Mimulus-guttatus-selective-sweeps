"""Reuses the frozen 25-kb pixy-2.2.4 workflow
(selection_scans/window_stats_25kb_callable30_20261108/software/calculate.py) UNCHANGED:
same source all-sites VCF, DP>=3/complete-GT mask, SNPable+failed-variant mask,
duplicate-record rules, 25-kb windows and checkpointing. Only `summarize` and
`pbs_rows` are replaced at import time (monkeypatch, file not edited) so that each
window is summarized for the FULL/NO_G2PLUS/OUTCROSSED_ONLY sample sets (native pixy
calc_pi / calc_watterson_theta / calc_tajima_d) and for 1000 sample-size-matched random
draws (vectorized re-implementation of the same per-site pixy formulas; checked
against native on the observed sets in every window). Output goes to this folder only.
"""
import sys,json,math
from pathlib import Path
W=Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/window_stats_25kb_callable30_20261108/software')
sys.path.insert(0,str(W))
import calculate as C
import numpy as np, allel, cyvcf2
D=Path(__file__).resolve().parents[1]
SETS=json.load(open(D/'design/sample_sets.json'))['sets']
OBS=[s for s in SETS if s['kind']=='observed'];DRAW=[s for s in SETS if s['kind']!='observed']
hdr=cyvcf2.VCF(C.policy()['source_vcf']);mp=dict(C.groups());ORDER=[s for s in hdr.samples if s in mp];hdr.close()
assert len(ORDER)==131
COL={s:i for i,s in enumerate(ORDER)}
OBSIDX=[[COL[x] for x in s['samples']] for s in OBS]
def member(sets):
    M=np.zeros((131,len(sets)),np.float64)
    for j,s in enumerate(sets):M[[COL[x] for x in s['samples']],j]=1
    return M
MALL=member(OBS+DRAW)
H=np.array([float(C.calc._harmonic_sum(n)) if n>1 else np.inf for n in range(0,2*31)])
def vec(gt):
    a=np.asarray(gt);called=(a>=0).all(axis=2).astype(np.float64);dos=((a==1).sum(axis=2)*called).astype(np.float64)
    n=(2*called@MALL);x=dos@MALL  # sites x sets
    ni=n.astype(np.int64)
    diffs=x*(n-x);comps=n*(n-1)/2
    seg=(x>0)&(x<n)
    theta=np.where(seg,1.0/H[ni],0.0).sum(0)
    with np.errstate(divide='ignore',invalid='ignore'):mpd=np.where(n>=2,diffs/np.where(comps>0,comps,1),0.0)
    return np.vstack([diffs.sum(0),comps.sum(0),theta,(n>0).sum(0),mpd.sum(0),np.where(n>0,n,0).sum(0),seg.sum(0)]).T
def summarize(gt,positions,chrom,start,end,mask_bp,index):
    raw=allel.GenotypeArray(gt)
    for g,idx in index.items():assert [ORDER[i] for i in idx]==[s for s,gg in C.groups() if gg==g] or sorted(ORDER[i] for i in idx)==sorted(s for s,gg in C.groups() if gg==g)
    base=dict(chrom=chrom,start0=start,end0=end,physical_bp=end-start,mask_callable_bp=mask_bp,mask_callable_fraction=mask_bp/(end-start),
        full_width=(end-start==25000),mask_pass30=mask_bp>=(end-start)*.30,mask_pass40=mask_bp>=(end-start)*.40,source_records_in_mask=len(gt))
    rr=[]
    for s,idx in zip(OBS,OBSIDX):
        a=raw.take(idx,axis=1);n=a.is_called().sum(axis=1)*2
        rec=dict(base,set_id=s['id'],group=s['group'],sample_set=s['set'],n_diploids=s['n'],observed_sites=int((n>0).sum()),
                 segregating_sites=int(a.count_alleles(max_allele=1).is_segregating().sum()))
        if len(gt) and (n>0).any():
            pi=C.calc.calc_pi(a);tw=C.calc.calc_watterson_theta(a);td=C.calc.calc_tajima_d(a)
            rec.update(pi=C.scalar(pi.avg_pi),pi_count_diffs=C.scalar(pi.total_diffs),pi_count_comparisons=C.scalar(pi.total_comps),
                theta_w=C.scalar(tw.avg_theta),theta_w_raw=C.scalar(tw.raw_theta),theta_w_observed_sites=tw.num_sites,
                tajimas_d=C.scalar(td.tajima_d),tajima_raw_pi=C.scalar(td.raw_pi),tajima_raw_theta=C.scalar(td.watterson_theta),
                tajima_stdev=C.scalar(td.d_stdev),tajima_nsum=td.total_allele_count,tajima_mutations=td.num_mutations)
        rr.append(rec)
    # vectorized observed+draw components; parity with native for observed sets
    if len(gt):
        V=vec(gt)
        for j,rec in enumerate(rr):
            if rec.get('pi_count_diffs') is not None:
                ref=[rec['pi_count_diffs'],rec['pi_count_comparisons'],rec['theta_w_raw'],rec['theta_w_observed_sites'],rec['tajima_raw_pi'],rec['tajima_nsum'],rec['tajima_mutations']]
                assert np.allclose(V[j],ref,rtol=1e-9,atol=1e-9),('vectorized/native mismatch',chrom,start,rec['set_id'],V[j],ref)
        a=np.asarray(gt);called=(a>=0).all(axis=2);het=called&(a[:,:,0]!=a[:,:,1])
        samp=np.vstack([het.sum(0),called.sum(0)]).T
    else:V=np.zeros((len(OBS)+len(DRAW),7));samp=np.zeros((131,2))
    out=D/'runs'/chrom;out.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(out/f'components_{start:09d}.npz',sets=V.astype(np.float64),sample_het_called=samp.astype(np.int64))
    return rr,[]
C.summarize=summarize
def verify():
    # Same frozen-hash check as calculate.verify, except the PBS triad table, which this
    # analysis does not use (pbs_rows replaced) and which was edited after the 25-kb run.
    for p,h in C.read(C.ROOT/'design/source_hashes.json').items():
        if p.endswith('pbs_window_scan_comparisons.tsv'):continue
        assert C.sha(p)==h,('Frozen source changed',p)
C.verify=verify
C.pbs_rows=lambda *a,**k:[]
if __name__=='__main__':
    i=int(sys.argv[1]);stop=int(sys.argv[2]) if len(sys.argv)>2 else None
    C.run(i,stop,str(D/'runs'/(f'chrom_{i:04d}' if stop is None else f'check_{i:04d}')))
