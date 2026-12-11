"""Identical fourfold ascertainment, projected SFS and unphased LD for both sources.

The compiled moments 1.6.1 estimators receive exact 3x3 genotype counts.
No haplotype phase or simulated genealogy is an inference feature.
"""
from functools import lru_cache
import numpy as np
from scipy.stats import hypergeom

N_ANC=23
N_TOTAL=45
N_HAP=2*N_TOTAL

EDGES=np.array([500,1000,2000,5000,10000,20000,50000,100000])

def ascertain(g):
    g=np.asarray(g,dtype=np.int8).copy()
    g[(g<0).any(2)]=-1  # A partially missing diploid is entirely missing.
    nA=(g[:,:N_ANC]>=0).sum((1,2));nD=(g[:,N_ANC:]>=0).sum((1,2))
    keep=(nA>=20)&(nD>=20)&((N_HAP-nA-nD)/N_HAP<.2)
    return g,keep

@lru_cache(maxsize=100000)
def projection(n,k):
    return hypergeom.pmf(np.arange(21),n,k,20)

def sfs(g):
    nA=(g[:,:N_ANC]>=0).sum((1,2));nD=(g[:,N_ANC:]>=0).sum((1,2))
    kA=np.maximum(g[:,:N_ANC],0).sum((1,2));kD=np.maximum(g[:,N_ANC:],0).sum((1,2))
    keys,counts=np.unique(np.stack([nA,kA,nD,kD],axis=1),axis=0,return_counts=True)
    fs=np.zeros((21,21))
    for (n,a,m,b),c in zip(keys,counts):
        fs+=c*np.outer(projection(int(n),int(a)),projection(int(m),int(b)))
    total=np.add.outer(np.arange(21),np.arange(21));fold=fs+np.where(total>20,fs,0)[::-1,::-1]
    fold[total>20]=0;mid=total==20;fold[mid]=.5*(fs+fs[::-1,::-1])[mid]
    assert np.isclose(fs.sum(),len(g)) and np.isclose(fold.sum(),len(g))
    return fs,fold

def scalar_summaries(fs,L):
    a,b=np.indices((21,21));p=a/20;q=b/20
    piA=float((fs*2*a*(20-a)/(20*19)).sum()/L)
    piD=float((fs*2*b*(20-b)/(20*19)).sum()/L)
    dxy=float((fs*(p*(1-q)+q*(1-p))).sum()/L)
    result=dict(callable_sites=int(L),pi_A=piA,pi_D=piD,dxy=dxy,
        net_divergence=dxy-(piA+piD)/2,F2=dxy-(piA+piD)/2,
        hudson_Fst=(dxy-(piA+piD)/2)/dxy if dxy>0 else None,
        private_A=float(fs[((a>0)&(a<20))&((b==0)|(b==20))].sum()/L),
        private_D=float(fs[((b>0)&(b<20))&((a==0)|(a==20))].sum()/L),
        shared_polymorphism=float(fs[(a>0)&(a<20)&(b>0)&(b<20)].sum()/L),
        fixed_difference=float((fs[0,20]+fs[20,0])/L))
    n=20;a1=np.sum(1/np.arange(1,n));a2=np.sum(1/np.arange(1,n)**2)
    b1=(n+1)/(3*(n-1));b2=2*(n*n+n+3)/(9*n*(n-1))
    e1=(b1-1/a1)/a1;e2=(b2-(n+2)/(a1*n)+a2/a1**2)/(a1*a1+a2)
    for label,mask,pi in [('A',(a>0)&(a<20),piA),('D',(b>0)&(b<20),piD)]:
        S=float(fs[mask].sum());den=np.sqrt(max(0,e1*S+e2*S*(S-1)))
        result['thetaW_'+label]=S/a1/L
        result['TajimaD_projected_'+label]=(pi*L-S/a1)/den if den>0 else None
    return result

def dosage(g):
    return np.where((g<0).any(2),-1,g.sum(2)).astype(np.int8)

def pair_indices(pos):
    # Never allocate a full square matrix. Upper endpoint is half-open.
    for i in range(len(pos)-1):
        lo=np.searchsorted(pos,pos[i]+EDGES[0],side='left')
        hi=np.searchsorted(pos,pos[i]+EDGES[-1],side='left')
        if hi>lo:
            j=np.arange(max(i+1,lo),hi);yield np.full(len(j),i,dtype=int),j

def genotype_counts(G,left,right):
    arrays=[]
    for cols in [slice(0,N_ANC),slice(N_ANC,N_TOTAL)]:
        x=G[left,cols];y=G[right,cols];ok=(x>=0)&(y>=0)
        code=x.astype(int)*3+y
        arrays.append(np.stack([((code==c)&ok).sum(1) for c in range(9)]))
    return np.asarray(arrays,dtype=np.int64)

def ld(pos,g,calculate=True):
    G=dosage(g);n=(G>=0).sum(1)*2;k=np.maximum(G,0).sum(1);f=k/np.maximum(n,1)
    keep=(f>=.05)&(f<=.95);G=G[keep];pos=pos[keep]
    nbin=len(EDGES)-1;counts=np.zeros(nbin,dtype=np.int64)
    names=[];sums=None;valid=None;r2sum=np.zeros((2,nbin));r2n=np.zeros((2,nbin),dtype=np.int64)
    if calculate:
        from moments.LD import Parsing,Util
        assert Parsing.ld_extensions==1
        names=Util.moment_names(2)[0];sums=np.zeros((nbin,len(names)));valid=np.zeros_like(sums,dtype=np.int64)
    for left,right in pair_indices(pos):
        bins=np.searchsorted(EDGES,pos[right]-pos[left],side='right')-1
        cs=genotype_counts(G,left,right);enough=(cs.sum(1)>=4).all(0)
        counts+=np.bincount(bins[enough],minlength=nbin)
        if calculate and enough.any():
            for j,name in enumerate(names):
                values=Parsing._call_sgc(name,cs[:,:,enough],True);bs=bins[enough];good=np.isfinite(values)
                sums[:,j]+=np.bincount(bs[good],weights=values[good],minlength=nbin)
                valid[:,j]+=np.bincount(bs[good],minlength=nbin)
        # Descriptive dosage r2 additionally requires within-population MAF5%.
        for gi,cols in enumerate([slice(0,N_ANC),slice(N_ANC,N_TOTAL)]):
            x=G[left,cols].astype(float);y=G[right,cols].astype(float);ok=(x>=0)&(y>=0);nn=ok.sum(1)
            x=np.where(ok,x,0);y=np.where(ok,y,0);mx=x.sum(1)/np.maximum(nn,1);my=y.sum(1)/np.maximum(nn,1)
            vx=(x*x).sum(1)-nn*mx*mx;vy=(y*y).sum(1)-nn*my*my;cov=(x*y).sum(1)-nn*mx*my
            usable=(nn>=4)&(mx>=.1)&(mx<=1.9)&(my>=.1)&(my<=1.9)&(vx>0)&(vy>0)
            vv=cov[usable]**2/(vx[usable]*vy[usable]);bb=bins[usable]
            r2sum[gi]+=np.bincount(bb,weights=vv,minlength=nbin);r2n[gi]+=np.bincount(bb,minlength=nbin)
    return dict(edges=EDGES,ld_names=np.array(names),ld_sums=sums if calculate else np.empty(0),
        ld_valid=valid if calculate else np.empty(0),ld_pair_counts=counts,
        dosage_r2_sum=r2sum,dosage_r2_count=r2n,ld_pooled_MAF=.05)

def summarize(pos,g,calculate_ld=False):
    fs,fold=sfs(g);result=scalar_summaries(fs,len(g));values=ld(pos,g,calculate_ld)
    values.update(unfolded=fs,folded=fold)
    return result,values
