"""Pinned native computation plus per-core boundary diagnostics; no scoring edits."""
from pathlib import Path
import gzip,json,os,shutil,subprocess,time
import numpy as np
import pandas as pd
from scipy.special import erfc
import resource_helpers as H

RAW=['uiHS','uRiHS1','uRiHS0','uiHSL']

def norm_input(data):
    if not len(data):return data.copy()
    # Exact native filter after six-decimal text output.
    return data[(data[['iHH1','iHH0','iHHL1','iHHL0']]!=0).all(1)].copy()

def encode(folder,pos,hap,ids=None):
    folder.mkdir(parents=True,exist_ok=True);pos=np.asarray(pos,float)
    assert hap.shape[0]==len(pos) and hap.shape[1]%2==0 and np.isin(hap,[0,1]).all()
    assert np.all(np.diff(pos)>=0) and np.all((pos>=0)&(pos<2_000_000_000))
    ids=np.arange(len(pos)) if ids is None else np.asarray(ids)
    # Author physical coordinate field is integer. Preserve the original exact
    # fractional discoal coordinates in the genetic map; unique IDs preserve
    # distinct SNP records sharing an integer bp. No nudging/deletion/redraw.
    native_bp=np.floor(pos).astype(np.int64)+1
    with (folder/'input.hap').open('wb') as f:
        for row in np.ascontiguousarray(hap.T,dtype=np.uint8):f.write((row+48).tobytes()+b'\n')
    with (folder/'input.map').open('w') as f:
        for j,p,b in zip(ids,pos,native_bp):f.write(f'1\tv{j}\t{p*4e-6:.15g}\t{b}\n')
    return dict(rows=len(pos),haplotypes=hap.shape[1],integer_coordinate_ties=int((np.diff(native_bp)==0).sum()),
        fractional_genetic_coordinates_preserved=True)

def run(folder,pos,hap,radius,start=250000,end=300000,threads=None,executable=None,details=False,ids=None):
    folder=Path(folder);dest=folder/'scores.tsv.gz'
    if (folder/'completion.json').exists():return H.read(folder/'completion.json')
    layout=encode(folder,pos,hap,ids);N=hap.shape[1]
    core=(pos>=start)&(pos<end);ac=hap.sum(1);maf=(ac/N>=.05)&(ac/N<=.95)&(ac>=2)&(N-ac>=2)
    index=np.arange(len(pos));flank=(index>=radius)&(index<len(pos)-radius)
    intended=int((core&maf).sum());eligible=int((core&maf&flank).sum())
    base=dict(layout,radius=radius,MAF_eligible_cores=intended,SNP_flank_eligible_cores=eligible,
        context_SNPs=len(pos),target_SNPs=int(core.sum()))
    if len(pos)<2*radius+1 or not eligible:
        H.write(folder/'completion.json',dict(base,state='complete',reason='insufficient_SNP_flanks_or_no_polymorphic_MAF_core',scored_cores=0,seconds=0.0))
        (folder/'input.hap').unlink();(folder/'input.map').unlink();return H.read(folder/'completion.json')
    exe=executable or H.ROOT/'bin/HaploSweep';threads=threads or int(os.environ.get('SLURM_CPUS_PER_TASK','2'))
    cmd=[str(exe),'calc','-i',str(folder/'input.hap'),'-m',str(folder/'input.map'),'-w',str(radius),
        '-e','250000','-maf','.05','-cutoff','.05','-gap-scale','20000','-max-gap','200000',
        '-trunc-ok','0','-trunc','.5','-t',str(threads),'-region',f'{start+1}-{end}','-o1',str(dest)]
    if details:cmd+=['-o2',str(folder/'details.tsv.gz')]
    began=time.time();budget=float(os.environ.get('HS_CASE_SECONDS','900'))
    with (folder/'native.log').open('w') as log:
        log.write(json.dumps(cmd)+'\n');log.flush()
        subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=budget)
    log=(folder/'native.log').read_text()
    if 'finished!' not in log or not dest.exists():raise RuntimeError('Native empty/error exit: '+log[-1500:])
    d=pd.read_csv(dest,sep='\t');required=['#locusID','physicalPos',"'1'_freq",'iHH1','iHH0','iHHL1','iHHL0']+RAW
    assert set(required)<=set(d.columns),('Malformed native output',dest,list(d.columns))
    assert len(d)<=eligible and not d['#locusID'].duplicated().any()
    if len(d):assert d.physicalPos.between(start+1,end).all()
    diag=Path(str(dest)+'.diag.tsv')
    if diag.exists():
        z=pd.read_csv(diag,sep='\t');assert len(z)==eligible and int(z.scored.sum())==len(d)
        with diag.open('rb') as source,gzip.open(str(diag)+'.gz','wb') as target:shutil.copyfileobj(source,target)
        diag.unlink();extra=dict(capped_core_count=int((z.cap_events>0).sum()),edge_core_count=int((z.edge_events>0).sum()),
            gap_core_count=int((z.gap_events>0).sum()),EHH_curve_calls=int(z.EHH_calls.sum()))
    else:extra={}
    # Keep exactly the native six-decimal raw ratios for author-normalization parity.
    finite=np.isfinite(d[RAW]).all(1) if len(d) else np.empty(0,bool)
    result=dict(base,**extra,state='complete',scored_cores=len(d),finite_raw_all_four=int(finite.sum()),
        seconds=time.time()-began,threads=threads,source_executable=str(exe))
    H.write(folder/'completion.json',result)
    (folder/'input.hap').unlink();(folder/'input.map').unlink()
    return result

def raw(folder):
    f=Path(folder)/'scores.tsv.gz'
    return pd.read_csv(f,sep='\t') if f.exists() else pd.DataFrame(columns=['#locusID',"'1'_freq"]+RAW)

def fit_norm(data):
    """Native moving-frequency moments, fit only on reference-neutral rows."""
    data=norm_input(data);result={}
    if not len(data):return result
    freq=data["'1'_freq"].to_numpy()
    for f in sorted(data["'1'_freq"].unique()):
        near=np.abs(freq-f)<=.005;result[f'{f:.6f}']={}
        for k in RAW:
            a=data.loc[near,k].to_numpy();a=a[np.isfinite(a)]
            result[f'{f:.6f}'][k]=dict(n=len(a),mean=float(a.mean()) if len(a) else None,
                sd=1.0 if len(a)==1 else float(a.std(ddof=1)) if len(a)>1 else None)
    return result

def norm(data,reference):
    d=norm_input(data);names={'uiHS':'iHS','uRiHS1':'RiHS1','uRiHS0':'RiHS0','uiHSL':'iHSL'}
    for k,name in names.items():
        values=[]
        for f,x in zip(d["'1'_freq"],d[k]):
            m=reference.get(f'{f:.6f}',{}).get(k,{})
            v=(x-m['mean'])/m['sd'] if m.get('sd') is not None and m['sd']>0 and np.isfinite(x) else np.nan
            values.append(v)
        d[name]=values
    d['abs_iHSL']=d.iHSL.abs();d['RiHS_selected']=np.where(d.iHSL>=0,d.RiHS1,d.RiHS0)
    d['RiHSL']=d.iHSL*d.iHSL+d.RiHS_selected*d.RiHS_selected
    d['p_iHSL_stable']=erfc(d.abs_iHSL/np.sqrt(2));d['p_RiHSL_stable']=np.exp(-d.RiHSL/2)
    return d

def representative(data,reference):
    d=norm(data,reference);finite=np.isfinite(d.iHSL)
    if not finite.any():return dict(detection_scorable=False,typing_scorable=False,reason='no_finite_frequency_normalized_iHSL',
        cores=len(d),finite_detection_cores=0)
    # Never substitute a lower, typable core for the strongest detection core.
    peak=d.loc[finite].sort_values(['abs_iHSL','#locusID'],ascending=[False,True]).iloc[0]
    return dict(detection_scorable=True,typing_scorable=bool(np.isfinite(peak.RiHS_selected)),reason='',
        cores=len(d),finite_detection_cores=int(finite.sum()),peak_locusID=peak['#locusID'],
        peak_abs_iHSL=float(peak.abs_iHSL),peak_iHSL=float(peak.iHSL),
        peak_RiHS=float(peak.RiHS_selected) if np.isfinite(peak.RiHS_selected) else None,
        peak_derived_frequency=float(peak["'1'_freq"]),peak_native_position1=int(peak.physicalPos))
