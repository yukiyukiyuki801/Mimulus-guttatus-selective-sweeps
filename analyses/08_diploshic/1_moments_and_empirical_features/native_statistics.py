import numpy as np

def summaries(genotypes,positions,mask,seed):
 nd=genotypes.shape[1] if genotypes.ndim==3 else genotypes.shape[1]//2
 g=genotypes.reshape(len(positions),nd,2);valid=(g>=0).all(2)&(g<=1).all(2);n=valid.sum(1)*2;k=np.where(valid[:,:,None],g,0).sum((1,2));keep=(n>=2)&(k>0)&(k<n);pi=np.divide(2*k*(n-k),n*(n-1),out=np.zeros(len(n),float),where=n>1).sum()/max(1,int(mask.sum()));het=np.divide(((g[:,:,0]!=g[:,:,1])&valid).sum(1),valid.sum(1),out=np.zeros(len(n),float),where=valid.sum(1)>0).sum()/max(1,int(mask.sum()))
 out=dict(pi=float(pi),heterozygosity_per_callable_bp=float(het),segregating_sites=int(keep.sum()),callable_bp=int(mask.sum()))
 ii=np.flatnonzero(keep & (np.minimum(k,n-k)>=.05*n));pos=positions[ii];dosage=g[ii].sum(2).astype(float);dosage[~valid[ii]]=np.nan;rng=np.random.default_rng(seed)
 for lo,hi in [(0,5000),(5000,20000),(20000,100000)]:
  vals=[]
  if len(pos)>1:
   starts=rng.integers(len(pos),size=1500)
   for i in starts:
    a=np.searchsorted(pos,pos[i]+max(1,lo),side='left');b=np.searchsorted(pos,pos[i]+hi,side='right')
    if b<=a:continue
    j=int(rng.integers(a,b));x=dosage[i];y=dosage[j];ok=np.isfinite(x)&np.isfinite(y)
    if ok.sum()<8:continue
    x=x[ok]-x[ok].mean();y=y[ok]-y[ok].mean();den=np.dot(x,x)*np.dot(y,y)
    if den>0:vals.append(float(np.dot(x,y)**2/den))
  out[f'LD_{lo}_{hi}']=float(np.mean(vals)) if vals else None;out[f'LD_pairs_{lo}_{hi}']=len(vals)
 return out

import numpy as np

def project(g,pp,mask):
    """Exact hypergeometric projection; folded likelihood removes polarization dependence."""
    from scipy.stats import hypergeom
    valid=(g>=0).all(2)&(g<=1).all(2);n=2*valid.sum(1);k=np.where(valid[:,:,None],g,0).sum((1,2))
    ok=n>=20;mask=mask.copy();mask[pp[~ok]]=False
    pp=pp[ok];g=g[ok];n=n[ok];k=k[ok]
    pairs,counts=np.unique(np.column_stack([n,k]),axis=0,return_counts=True)
    fs=np.zeros(21)
    for (nn,kk),count in zip(pairs,counts):fs+=count*hypergeom.pmf(np.arange(21),int(nn),int(kk),20)
    assert int(mask.sum())>=len(g)
    fs[0]+=int(mask.sum())-len(g)
    assert np.isclose(fs.sum(),mask.sum())
    return fs,pp,g,mask

import numpy as np

def variance_components(g, pops):
    import allel
    subset = [p['indices'] for p in pops if len(p['indices']) >= 2]
    with np.errstate(divide='ignore', invalid='ignore'):
        a,b,c = allel.weir_cockerham_fst(g, subset, max_allele=1, blen=5000)
    ok = np.isfinite(a)&np.isfinite(b)&np.isfinite(c)
    A,B,C = float(a[ok].sum()),float(b[ok].sum()),float(c[ok].sum())
    return dict(A=A, B=B, C=C, FST=A/(A+B+C), FIS=B/(B+C))
