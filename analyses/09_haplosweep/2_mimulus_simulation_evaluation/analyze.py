"""Frozen, independent selected-SNP evaluation; no empirical type prediction."""
from pathlib import Path
import json, math, sqlite3, subprocess, time
import numpy as np
import pandas as pd
from scipy.special import erfc
from scipy.spatial import cKDTree
from scipy.stats import rankdata
import resource_helpers as H

TRUTHS=['NEUTRAL','HARD','SOFT']
RAW=['uiHS','uRiHS1','uRiHS0','uiHSL']
NAMES=['iHS','RiHS1','RiHS0','iHSL']

def verify_report():
    for p,h in H.read(H.ROOT/'design/report_code_hashes.json').items():
        assert H.digest(p)==h,('Frozen evaluation code changed',p)

def read_cases(name):
    rows=[];attempts=[];audits=[]
    for b in H.cases():
        if b['cohort']!=name:continue
        assert H.done('worker',b['id'])
        con=sqlite3.connect(H.directory('worker',b['id'])/'cases.sqlite')
        for raw, in con.execute('SELECT data FROM accepted ORDER BY rep'):
            x=json.loads(raw)
            rows.append(dict(cohort=name,truth=x['truth'],role=x['role'],rep=x['rep'],attempt=x['attempt'],
                             batch=b['id'],**x['parameters'],**x['score']))
        for state,n in con.execute('SELECT state,COUNT(*) FROM attempts GROUP BY state'):
            attempts.append(dict(cohort=name,truth=b['truth'],role=b['role'],batch=b['id'],state=state,n=n))
        if con.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='founder_audit'").fetchone():
            for rep,old,new,action in con.execute('SELECT * FROM founder_audit'):
                old=json.loads(old);new=json.loads(new)
                audits.append(dict(cohort=name,batch=b['id'],rep=rep,truth=b['truth'],action=action,
                    original_native_origin_count=old['parameters']['founders'],
                    sampled_founders=new['parameters']['founders']))
        con.close()
    d=pd.DataFrame(rows)
    for key in RAW+["'1'_freq",'iHH1','iHH0','iHHL1','iHHL0']:
        if key not in d:d[key]=np.nan
        d[key]=pd.to_numeric(d[key],errors='coerce')
    d['case_id']=d.truth+'_'+d.role+'_'+d.rep.astype(str)
    assert not d.case_id.duplicated().any()
    return d,pd.DataFrame(attempts),pd.DataFrame(audits)

def independence(d):
    """Audit finite hash-seed collisions before looking at outcomes."""
    d=d.copy();d['independent']=True;d['seed_exclusion']=''
    ref=d[d.role=='reference'].sort_values(['truth','rep'])
    repeated=ref[ref.seed.duplicated()].index
    d.loc[repeated,'independent']=False;d.loc[repeated,'seed_exclusion']='duplicate_reference_native_seed'
    refseeds=set(ref.seed)
    test=d[d.role=='heldout'].sort_values(['truth','rep'])
    overlap=test[test.seed.isin(refseeds)].index
    duplicate=test[test.seed.duplicated()].index
    d.loc[overlap,'independent']=False;d.loc[overlap,'seed_exclusion']='heldout_reference_native_seed_overlap'
    d.loc[duplicate,'independent']=False;d.loc[duplicate,'seed_exclusion']='duplicate_heldout_native_seed'
    return d

def native_input(d):
    values=d[['iHH1','iHH0','iHHL1','iHHL0']].to_numpy(float)
    return np.isfinite(values).all(1)&(values!=0).all(1)&np.isfinite(d["'1'_freq"])

def fit_norm(d,n):
    ref=d[native_input(d)];f=ref["'1'_freq"].to_numpy(float);rows=[]
    # Include every theoretical k/n, even if absent in the reference sample.
    for freq in np.unique(np.round(np.arange(1,n)/n,6)):
        near=np.abs(f-freq)<=.005
        for raw,name in zip(RAW,NAMES):
            x=ref.loc[near,raw].to_numpy(float);x=x[np.isfinite(x)]
            rows.append(dict(frequency=freq,raw=raw,normalized=name,n=len(x),
                             mean=float(x.mean()) if len(x) else np.nan,
                             sd=1. if len(x)==1 else float(x.std(ddof=1)) if len(x)>1 else np.nan))
    return pd.DataFrame(rows)

def normalize(d,moments):
    d=d.copy();f=d["'1'_freq"].round(6)
    for raw,name in zip(RAW,NAMES):
        m=moments[moments.raw==raw].set_index('frequency')
        mu=f.map(m['mean']);sd=f.map(m.sd);count=f.map(m.n)
        d[name]=(d[raw]-mu)/sd.where(sd>0)
        d.loc[~native_input(d),name]=np.nan
        d[name+'_normalization_N']=count
    d['abs_iHSL']=d.iHSL.abs();d['RiHS_selected']=np.where(d.iHSL>=0,d.RiHS1,d.RiHS0)
    d['RiHSL']=d.iHSL**2+d.RiHS_selected**2
    d['p_iHSL']=erfc(d.abs_iHSL/np.sqrt(2));d['p_RiHSL']=np.exp(-d.RiHSL/2)
    d['detection_available']=np.isfinite(d.iHSL)
    d['typing_available']=np.isfinite(d[['abs_iHSL','RiHS_selected']]).all(1)
    return d

def native_parity(ref,moments,out):
    raw=ref[native_input(ref)].copy();folder=out/'native_norm_inputs';folder.mkdir(exist_ok=True)
    if not len(raw):
        # Lack of an assessable reference is a method-availability result,
        # not a reason to crash or silently omit this cohort.
        return dict(native_normalization_math_parity=None,rows=0,
                    normalization_unavailable_reason='no_native_scorable_neutral_reference_core')
    x=raw.copy();x['#locusID']=x.case_id;x['chr']='1';x['physicalPos']=np.arange(1,len(x)+1)
    cols=['#locusID','chr','physicalPos',"'1'_freq",'iHH1','iHH0','iHHL1','iHHL0']+RAW
    x[cols].to_csv(folder/'reference.tsv',sep='\t',index=False,float_format='%.6f',na_rep='nan')
    destination=out/'native_reference_norm.tsv.gz';tool=H.read(H.ROOT/'design/tools.json')['haplosweep']
    with (out/'native_norm.log').open('w') as f:
        subprocess.run([tool,'norm','-dir',str(folder),'-bin','.01','-t','1','-out',str(destination)],
                       stdout=f,stderr=subprocess.STDOUT,check=True,timeout=3600)
    assert 'finished!' in (out/'native_norm.log').read_text()
    a=pd.read_csv(destination,sep='\t').set_index('#locusID')
    b=normalize(raw,moments).set_index('case_id');assert set(a.index)==set(b.index)
    a=a.loc[b.index];differences={}
    for col in NAMES+['RiHSL']:
        av=a[col].to_numpy(float);bv=b[col].to_numpy(float)
        assert np.array_equal(np.isfinite(av),np.isfinite(bv)),('Finite normalization parity',col)
        assert np.allclose(av,bv,rtol=3e-5,atol=2e-5,equal_nan=True),('Native normalization parity',col)
        differences[col]=float(np.nanmax(abs(av-bv))) if np.isfinite(av).any() else None
    return dict(native_normalization_math_parity=True,max_abs_error=differences,rows=len(raw))

def votes(reference,test,k=200):
    out=test.copy();ref=reference[reference.typing_available].sort_values('case_id')
    out['prediction']='UNTYPABLE';out['nearest_distance']=np.nan
    for label in TRUTHS:out['vote_'+label]=np.nan
    if len(ref)<k:return out
    good=out.typing_available
    if not good.any():return out
    points=ref[['abs_iHSL','RiHS_selected']].to_numpy(float)
    tree=cKDTree(points);target=out.loc[good,['abs_iHSL','RiHS_selected']].to_numpy(float)
    dist,idx=tree.query(target,k=k+1,workers=1)
    # If the kth distance ties, choose a stable case-ID ordering among ALL
    # equal-distance points. This implementation choice is not author code.
    tied=np.flatnonzero(np.isclose(dist[:,k-1],dist[:,k],rtol=1e-12,atol=1e-14))
    for j in tied:
        candidates=np.asarray(tree.query_ball_point(target[j],np.nextafter(dist[j,k],np.inf)),int)
        dd=((points[candidates]-target[j])**2).sum(1)
        chosen=np.lexsort((candidates,dd))[:k];idx[j,:k]=candidates[chosen]
    labels=ref.truth.to_numpy()[idx[:,:k]]
    counts=np.column_stack([(labels==label).sum(1) for label in TRUTHS])
    mx=counts.max(1);pred=np.array(TRUTHS,object)[counts.argmax(1)]
    pred[(counts==mx[:,None]).sum(1)>1]='AMBIGUOUS'
    out.loc[good,'prediction']=pred;out.loc[good,'nearest_distance']=dist[:,0]
    for j,label in enumerate(TRUTHS):out.loc[good,'vote_'+label]=counts[:,j]/k
    return out

def wilson(k,n):
    if not n:return np.nan,np.nan
    z=1.959963984540054;p=k/n;den=1+z*z/n
    mid=(p+z*z/(2*n))/den;half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return float(mid-half),float(mid+half)

def auc(y,score):
    y=np.asarray(y,bool);score=np.asarray(score,float);good=np.isfinite(score);y,score=y[good],score[good]
    a=int(y.sum());b=len(y)-a
    return (float((rankdata(score)[y].sum()-a*(a+1)/2)/(a*b)) if a and b else np.nan),len(y)

def correct_mask(d):
    return (d.prediction==d.truth)|((d.truth=='NEUTRAL')&(d.prediction=='NOT_DETECTED'))

def matrices(d,name):
    rows=[];perf=[]
    for truth in TRUTHS:
        x=d[d.truth==truth];n=len(x);k=int(correct_mask(x).sum())
        called=d[d.prediction.isin(['NEUTRAL','NOT_DETECTED'])] if truth=='NEUTRAL' else d[d.prediction==truth]
        lo,hi=wilson(k,n);plo,phi=wilson(k,len(called))
        perf.append(dict(scope=name,truth=truth,n=n,correct=k,recall=k/n if n else np.nan,
            recall_low=lo,recall_high=hi,predicted=len(called),precision=k/len(called) if len(called) else np.nan,
            precision_low=plo,precision_high=phi))
        for predicted in TRUTHS+['AMBIGUOUS','UNTYPABLE','NOT_DETECTED','UNASSESSABLE']:
            count=int((x.prediction==predicted).sum())
            rows.append(dict(scope=name,truth=truth,predicted=predicted,count=count,denominator=n,
                             fraction=count/n if n else np.nan))
    return rows,perf

def summarize(d):
    confusion=[];perf=[];summaries=[];detection=[];aucs=[];strata=[];roc=[]
    scopes=[('ungated_all',d)]
    for signal in ['iHSL','RiHSL']:
        p=d['p_'+signal];det=p<.01
        gated=d.copy();gated.loc[np.isfinite(p)&~det,'prediction']='NOT_DETECTED'
        gated.loc[~np.isfinite(p),'prediction']='UNASSESSABLE'
        scopes.extend([(signal+'_p01_all_attempted',gated),
                       (signal+'_p01_significant',d[det]),
                       (signal+'_p01_paper_HS_truth',d[det&d.truth.isin(['HARD','SOFT'])])])
        for alpha in [.01,.001,.0001]:
            for truth in TRUTHS:
                sub=d[d.truth==truth];n=len(sub);v=sub['p_'+signal];k=int((v<alpha).sum());lo,hi=wilson(k,n)
                detection.append(dict(signal=signal,alpha=alpha,truth=truth,n=n,finite=int(np.isfinite(v).sum()),
                    detected=k,all_attempted_rate=k/n if n else np.nan,low=lo,high=hi,
                    finite_only_rate=k/int(np.isfinite(v).sum()) if np.isfinite(v).any() else np.nan))
        for truth in TRUTHS:
            sub=d[d.truth==truth]
            power=(sub.iHSL>2.3263478740408408) if signal=='iHSL' else ((sub.RiHSL>9.21034037197618)&(sub.iHSL>0))
            k=int(power.sum());lo,hi=wilson(k,len(sub))
            detection.append(dict(signal=signal+'_paper_one_sided_power',alpha=.01,truth=truth,n=len(sub),
                finite=int(np.isfinite(sub['p_'+signal]).sum()),detected=k,
                all_attempted_rate=k/len(sub) if len(sub) else np.nan,low=lo,high=hi))
        for variable,bins in [('s',[0,.001,.005,.01,.05,.1,np.inf]),
            ('onset',[0,100,500,1000,1500,2000,np.inf]),('f0',[0,.001,.01,.05,.1,.2,1]),
            ('sample_selected_frequency',[0,.2,.4,.6,.8,1])]:
            values=pd.cut(d[variable],bins=bins,right=False)
            for interval in values.cat.categories:
                for truth in ['HARD','SOFT']:
                    sub=d[(values==interval)&(d.truth==truth)];k=int((sub.prediction==truth).sum())
                    sig=sub[sub['p_'+signal]<.01]
                    strata.append(dict(signal=signal,variable=variable,bin=str(interval),truth=truth,n=len(sub),
                        detected=len(sig),correct=k,unconditional_recall=k/len(sub) if len(sub) else np.nan,
                        significant_correct=int((sig.prediction==truth).sum()),
                        significant_recall=float((sig.prediction==truth).mean()) if len(sig) else np.nan))
    for name,sub in scopes:
        cm,pr=matrices(sub,name);confusion+=cm;perf+=pr
        applicable=[p for p in pr if p['n']>0]
        correct=int(correct_mask(sub).sum());n=len(sub);lo,hi=wilson(correct,n)
        summaries.append(dict(scope=name,n=n,correct=correct,accuracy=correct/n if n else np.nan,
            accuracy_low=lo,accuracy_high=hi,balanced_accuracy=float(np.mean([p['recall'] for p in applicable])) if applicable else np.nan,
            coverage_typable=float(sub.typing_available.mean()) if n else np.nan,
            significant_HS_truth_scope='paper_HS_truth' in name))
    contrasts=[('selection_vs_neutral',d.truth!='NEUTRAL','abs_iHSL',d),
               ('selection_vs_neutral',d.truth!='NEUTRAL','RiHSL',d),
               ('selection_vs_neutral',d.truth!='NEUTRAL','vote_selection',d),
               ('hard_vs_soft',d.truth=='HARD','vote_hard_conditional',d[d.truth!='NEUTRAL'])]
    d=d.copy();d['vote_selection']=d.vote_HARD+d.vote_SOFT
    d['vote_hard_conditional']=d.vote_HARD/(d.vote_HARD+d.vote_SOFT)
    for contrast,unused,score,sub in contrasts:
        sub=d.loc[sub.index];y=(sub.truth=='HARD') if contrast=='hard_vs_soft' else (sub.truth!='NEUTRAL')
        a,n=auc(y,sub[score]);aucs.append(dict(contrast=contrast,score=score,AUC=a,n=n,total=len(sub)))
        finite=np.isfinite(sub[score]);v=sub.loc[finite,score].to_numpy(float);yy=y[finite].to_numpy(bool)
        if yy.any() and (~yy).any():
            thresholds=np.unique(np.quantile(v,np.linspace(0,1,101)))
            for cutoff in np.r_[np.inf,thresholds[::-1],-np.inf]:
                hit=v>=cutoff
                roc.append(dict(contrast=contrast,score=score,threshold=cutoff,
                    FPR=float(hit[~yy].mean()),TPR=float(hit[yy].mean())))
    return {'confusion':confusion,'performance':perf,'summary':summaries,'detection':detection,
            'AUC':aucs,'parameter_strata':strata,'ROC':roc}

def analyze(i):
    H.verify();verify_report();c=H.read(H.ROOT/'design/cohorts.json')[i-1];name=c['name'];out=H.directory('analyze',i)
    d,attempts,audit=read_cases(name)
    for truth in TRUTHS:
        for role in ['reference','heldout']:
            assert len(d[(d.truth==truth)&(d.role==role)])==c[role],(name,truth,role)
    d=independence(d);d[~d.independent].to_csv(out/'seed_exclusions.tsv',sep='\t',index=False)
    ref=d[(d.role=='reference')&d.independent];neutral=ref[ref.truth=='NEUTRAL']
    moments=fit_norm(neutral,c['n']);moments.to_csv(out/'normalization.tsv',sep='\t',index=False)
    parity=native_parity(neutral,moments,out)
    z=normalize(d,moments);reference=z[(z.role=='reference')&z.independent]
    test=z[(z.role=='heldout')&z.independent];test=votes(reference,test)
    reference.to_csv(out/'reference_SNP_scores.tsv.gz',sep='\t',index=False)
    test.to_csv(out/'heldout_SNP_predictions.tsv.gz',sep='\t',index=False)
    attempts.to_csv(out/'attempt_states.tsv',sep='\t',index=False)
    audit.to_csv(out/'founder_audit.tsv',sep='\t',index=False)
    tables=summarize(test)
    for key,rows in tables.items():
        pd.DataFrame(rows).assign(cohort=name,kind=c['kind'],haplotypes=c['n']).to_csv(out/(key+'.tsv'),sep='\t',index=False)
    availability=[]
    for (role,truth),x in z.groupby(['role','truth']):
        availability.append(dict(cohort=name,role=role,truth=truth,attempted=len(x),independent=int(x.independent.sum()),
            finite_iHSL=int(x.detection_available.sum()),finite_typing=int(x.typing_available.sum()),
            native_scorable=int(x.scorable.sum())))
    pd.DataFrame(availability).to_csv(out/'availability.tsv',sep='\t',index=False)
    H.write(out/'completion.json',dict(state='complete',cohort=name,time=time.time(),**parity,
        reference_and_test_separate=True,seed_collisions_excluded_before_fitting=True,
        selected_SNP_benchmark=True,no_new_empirical_typing=True,
        simulated_normalization_driver_is_explicit_reconstruction=True))
