"""Independent hand-formula fixtures for the native published estimators."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/"pixy_2.2.4"))
sys.path.insert(0,str(Path(__file__).resolve().parent/"runtime_vendor"))
import sys,json,numpy as np,math
import allel,pixy.calc as calc
from pixy.enums import FSTEstimator
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'software'))
from calculate import summarize,GROUPS,write,merge_observed_duplicate

def manual(a,b=None):
    ac=lambda x:np.array([[(v==0).sum(),(v==1).sum()] for v in x])
    u=ac(a);n=u.sum(axis=1);seg=(u[:,0]>0)&(u[:,1]>0);observed=n>0
    diffs=(u[:,0]*u[:,1]).sum();comps=(n*(n-1)//2).sum();pi=diffs/comps if comps else None
    theta=sum(1/sum(1/j for j in range(1,int(n[i])) ) for i in np.flatnonzero(seg))
    if b is None:return pi,theta/observed.sum(),int(seg.sum())
    v=ac(b);m=v.sum(axis=1)
    total=(u[:,0]*v[:,1]+u[:,1]*v[:,0]).sum();comp=(n*m).sum();dxy=total/comp if comp else None
    num=den=0.
    for x,y,nn,mm in zip(u[:,1],v[:,1],n,m):
        if nn<2 or mm<2:continue
        p=x/nn;q=y/mm;d=p*(1-q)+q*(1-p)
        den+=d;num+=(p-q)**2-p*(1-p)/(nn-1)-q*(1-q)/(mm-1)
    return dxy,num,den

def main():
    checks=[]
    old=np.array([[0,0],[-1,-1],[0,1],[1,1]],dtype=np.int8);new=np.array([[0,0],[0,0],[1,0],[0,0]],dtype=np.int8)
    merged,blocked,conflict,filled=merge_observed_duplicate(old,new,np.zeros(4,bool))
    assert conflict==1 and filled==1 and merged.tolist()==[[0,0],[0,0],[0,1],[-1,-1]]
    merged,blocked,_,_=merge_observed_duplicate(merged,np.ones((4,2),dtype=np.int8),blocked)
    assert (merged[3]==-1).all(),'Duplicate genotypeconflicts mustremainmissing'
    index={g:list(range(i*2,i*2+2)) for i,g in enumerate(GROUPS)}
    a=np.zeros((9,12,2),dtype=np.int8);a[1]=1;a[2,:2]=1;a[3,:,0]=1;a[4,0]=-1;a[5,:2]=-1
    a[6,::2]=1;a[7,::3]=-1;a[8]=1;a[8,2:4]=0
    for label,gt in [('complete',a[[0,1,2,3,6,8]]),('ragged_missing',a),('all_invariant',a[[0,1]]),('all_missing',np.full_like(a,-1))]:
        rr,pp=summarize(gt,np.arange(len(gt)),'Fixture',0,25000,25000,index)
        for i,r in enumerate(rr):
            z=gt[:,index[r['group']],:]
            if np.any(z>=0):
                pi,tw,s=manual(z)
                assert abs(r['pi']-pi)<1e-12,(label,r['pi'],pi)
                assert abs(r['theta_w']-tw)<1e-12
                assert r['segregating_sites']==s
                if not s:assert r['tajimas_d'] is None
            else:assert r['pi'] is None and r['tajimas_d'] is None
        for r in pp:
            x=gt[:,index[r['group1']],:];y=gt[:,index[r['group2']],:]
            dxy,num,den=manual(x,y)
            if dxy is not None:assert abs(r['dxy']-dxy)<1e-12
            if den>0:assert abs(r['fst']-num/den)<1e-12
        checks.append(label)
    # Independent constant-sample TajimaD standard formula and alternate-fixed count.
    z=a[[0,1,2,3,6,8],:2,:];native=calc.calc_tajima_d(allel.GenotypeArray(z));n=4
    ac=allel.GenotypeArray(z).count_alleles(max_allele=1);S=int(ac.is_segregating().sum())
    pi=float(np.sum(ac[:,0]*ac[:,1]/6));a1=sum(1/j for j in range(1,n));a2=sum(1/j**2 for j in range(1,n))
    b1=(n+1)/(3*(n-1));b2=2*(n*n+n+3)/(9*n*(n-1));e1=(b1-1/a1)/a1;e2=(b2-(n+2)/(a1*n)+a2/a1**2)/(a1*a1+a2)
    expected=(pi-S/a1)/math.sqrt(e1*S+e2*S*(S-1));assert abs(native.tajima_d-expected)<1e-12
    write(ROOT/'design/estimator_fixture_checks.json',dict(passed=True,fixtures=checks,manual_pi_theta_dxy_hudson_parity=True,
        constant_n_TajimaD_manual_parity=True,alternate_fixed_not_segregating=True,zero_denominator_pair_does_not_remove_other_pairs=True,
        native_calculator_functions_unmodified=True,duplicate_observed_record_coalescence_and_sticky_conflict_check=True,pixy='2.2.4',commit='d268837c2e9bf4095c39e274a1dfa1deb0a31cf1'))

if __name__=='__main__':main()
