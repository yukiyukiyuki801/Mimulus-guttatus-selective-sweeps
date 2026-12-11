"""Match an empirical whole-genome spectrum to the local maximum called n.
Only polymorphism-conditioned spectra are supported here. No SNPs or genotype
calls are invented to force the author program's strict spectrum length check.
"""
from pathlib import Path
import os,json
import numpy as np
from scipy.stats import hypergeom
BASE=Path(os.environ.get('CH4_BASE',Path.cwd())).resolve();ROOT=BASE/'selection_scans/sweepfinder2_six_groups_20261026'
def spectrum_for(group,n):
 root=ROOT/'spectra'/group;original=root/'genome.sfs';a=np.loadtxt(original);N=len(a);assert np.array_equal(a[:,0].astype(int),np.arange(N));assert int(n)<=N and int(n)>=2
 if n==N:return original
 out=root/f'genome.projected_n{int(n)}.sfs'
 if out.exists():return out
 p=np.r_[a[:,1],0.];q=np.sum(hypergeom.pmf(np.arange(n+1)[:,None],N,np.arange(N+1)[None,:],n)*p[None,:],axis=1);retained=float(q[1:n].sum());assert retained>0 and np.all(q>=0);q[0]=q[n]=0;q/=q.sum();assert np.isclose(q.sum(),1)
 tmp=out.with_name(out.name+'.'+str(os.getpid())+'.tmp');np.savetxt(tmp,np.column_stack([np.arange(n),q[:n]]),fmt=['%d','%.14e'],delimiter='\t');tmp.replace(out)
 meta=out.with_suffix(out.suffix+'.json');meta.write_text(json.dumps(dict(original_haploid_n=N,projected_haploid_n=int(n),method='Hypergeometric projection of the same group genome-wide spectrum,conditioned on polymorphism;folded likelihood remains in SF2',probability_retained_polymorphic=retained,non_predictive_adjustment=True),indent=2)+'\n');return out
