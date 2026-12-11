"""Audit native per-SNP P values without the earlier window-maximum gate."""
from pathlib import Path
import sys,os,time,subprocess,fcntl
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from scipy.special import erfc
import paper_resources as H
from native import raw,norm,fit_norm,norm_input

def verify():
    H.verify()
    for p,h in H.read(H.ROOT/'design/paper_audit/code_hashes.json').items():assert H.digest(p)==h,p

def native_normalize(folder,files):
    inputs=folder/'native_input';inputs.mkdir(exist_ok=True)
    parts=[]
    for chrom,source in files:
        d=pd.read_csv(source,sep='\t');d['chr']=chrom;d['#locusID']=chrom+':'+d['#locusID'].astype(str)
        if not d['#locusID'].is_unique:
            # Author examples contain duplicate marker IDs; preserve each row
            # and original ID rather than dropping distinct SNP observations.
            d['original_locusID']=d['#locusID']
            d['#locusID']=[f'{chrom}:row{k}' for k in range(len(d))]
        d.to_csv(inputs/(chrom+'.tsv.gz'),sep='\t',index=False,float_format='%.6f')
        parts.append(d)
    dest=folder/'native_normalized.tsv.gz'
    command=[str(H.ROOT/'bin/HaploSweep_native'),'norm','-dir',str(inputs),'-bin','.01',
             '-t',os.environ.get('SLURM_CPUS_PER_TASK','1'),'-out',str(dest)]
    with (folder/'norm.log').open('w') as log:
        subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True,
                       timeout=int(os.environ.get('CH4_NATIVE_SECONDS','13000')))
    assert 'finished!' in (folder/'norm.log').read_text()
    data=pd.concat(parts,ignore_index=True);reference=fit_norm(data);d=norm(data,reference)
    H.write(folder/'genome_wide_frequency_normalization.json',reference)
    native=pd.read_csv(dest,sep='\t').set_index('#locusID')
    d=d.set_index('#locusID');assert set(native.index)==set(d.index) and d.index.is_unique
    native=native.loc[d.index]
    for col in ['iHS','RiHS1','RiHS0','iHSL','RiHSL']:
        assert np.allclose(d[col].to_numpy(float),pd.to_numeric(native[col],errors='coerce').to_numpy(float),
                           atol=1e-5,rtol=1e-5,equal_nan=True),('Native normalization mismatch',col)
    d['native_P_iHSL']=pd.to_numeric(native['p(iHSL)'],errors='coerce')
    d['native_P_RiHSL']=pd.to_numeric(native['p(RiHSL)'],errors='coerce')
    d['P_iHSL_two_sided']=d.p_iHSL_stable;d['P_RiHSL_upper']=d.p_RiHSL_stable
    d['P_iHSL_derived_one_sided']=erfc(d.iHSL/np.sqrt(2))/2
    d.reset_index().to_csv(folder/'SNP_pvalues.tsv.gz',sep='\t',index=False)
    # These are transformed copies; remove only after authoritative outputs exist.
    for p in inputs.iterdir():p.unlink()
    inputs.rmdir()
    return d

def counts(d,group,kind):
    rows=[]
    for method,col in [('iHSL','P_iHSL_two_sided'),('RiHSL','P_RiHSL_upper')]:
        finite=np.isfinite(d[col]);z=d[col]
        for p in [.01,.001,.0001]:
            rows.append(dict(group=group,input=kind,detector=method,P_cutoff=p,native_rows=len(d),
                finite_P=int(finite.sum()),significant_SNPs=int((finite&(z<p)).sum()),
                fraction_of_finite=float((z[finite]<p).mean()) if finite.any() else None,
                pointwise_P_not_window_or_genome_FDR=True))
    return rows

def paper_snp(i):
    verify();out=H.directory('paper_snp',i);groups=H.read(H.ROOT/'design/contract.json')['groups'];g=groups[i-1]
    cases=[c for c in H.read(H.ROOT/'design/empirical_cases.json') if c['group']==g]
    files=[(c['chrom'],H.directory('empirical',c['id'])/'whole/scores.tsv.gz') for c in cases]
    assert len(files)==14 and all(p.exists() for _,p in files)
    d=native_normalize(out,files)
    old=[]
    for bg in ['structured_observed','discoal_ideal']:
        tr=H.read(H.directory('analyze',i)/f'{bg}_reference_neutral_normalization.json')
        for f,ref in tr.items():
            now=H.read(out/'genome_wide_frequency_normalization.json').get(f,{})
            for stat in ['uiHSL','uRiHS1','uRiHS0']:
                old.append(dict(group=g,background=bg,frequency=f,stat=stat,old_mean=ref[stat]['mean'],
                                old_sd=ref[stat]['sd'],genome_mean=now.get(stat,{}).get('mean'),genome_sd=now.get(stat,{}).get('sd')))
    H.table(out/'normalization_comparison.tsv',old)
    H.table(out/'point_P_counts.tsv',counts(d,g,'empirical_own_genome_normalization'))
    windows=[]
    q=d.copy();q['start0']=((q.physicalPos-1)//50000)*50000
    for (chrom,start),z in q.groupby(['chr','start0']):
        rows=dict(group=g,chrom=chrom,start0=int(start),SNPs=len(z),
            minimum_point_P_iHSL=float(z.P_iHSL_two_sided.min()) if z.P_iHSL_two_sided.notna().any() else None,
            minimum_point_P_RiHSL=float(z.P_RiHSL_upper.min()) if z.P_RiHSL_upper.notna().any() else None)
        for cutoff in [.01,.001,.0001]:
            for col in ['P_iHSL_two_sided','P_RiHSL_upper']:rows[f'{col}_below_{cutoff}']=int((z[col]<cutoff).sum())
        windows.append(rows)
    H.table(out/'SNP_P_counts_by50kb.tsv',windows)
    H.write(out/'completion.json',dict(state='complete',group=g,all_14_chromosomes_normalized_together=True,
        native_norm_numeric_parity=True,per_SNP_P_values=True,no_window_detection_gate=True,
        no_new_genetic_or_native_calc=True,native_rows=len(d),hard_soft_types_not_recalibrated=True))

def paper_demo(i):
    verify();kind=['neutral','sweep'][i-1];out=H.directory('paper_demo',i);folder=out/'calc';folder.mkdir(exist_ok=True)
    source=H.B/'tools/HaploSweep/testdata';dest=folder/'scores.tsv.gz'
    command=[str(H.ROOT/'bin/HaploSweep_native'),'calc','-i',str(source/(kind+'.vcf.gz')),
             '-m',str(source/(kind+'.map')),'-t',os.environ.get('SLURM_CPUS_PER_TASK','1'),'-o1',str(dest)]
    if not dest.exists() or 'finished!' not in (out/'calc.log').read_text():
        with (out/'calc.log').open('w') as log:subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True,
            timeout=int(os.environ.get('CH4_NATIVE_SECONDS','13000')))
    assert 'finished!' in (out/'calc.log').read_text()
    d=native_normalize(out,[(kind,dest)]);H.table(out/'point_P_counts.tsv',counts(d,kind,'author_bundled_example_default_settings'))
    if kind=='sweep':d.loc[d.physicalPos==10000000].reset_index().to_csv(out/'adaptive_site_10Mb.tsv',sep='\t',index=False)
    H.write(out/'completion.json',dict(state='complete',example=kind,native_default_400_radius_and1Mb_extension=True,
        native_norm_parity=True,author_commands_reproduced=True,no_new_genetic_simulations=True,native_rows=len(d)))

def tick():
    verify();H.ensure('paper_snp',list(range(1,7)));H.ensure('paper_demo',[1,2])
    complete=all(H.done('paper_snp',i) for i in range(1,7)) and all(H.done('paper_demo',i) for i in [1,2])
    status=dict(state='complete' if complete else 'running',time=time.time(),
        empirical_groups=sum(H.done('paper_snp',i) for i in range(1,7)),author_examples=sum(H.done('paper_demo',i) for i in [1,2]),
        earlier_window_results_preserved=True)
    H.write(H.ROOT/'results/paper_SNP_status.json',status)
    if complete:
        pd.concat([pd.read_csv(H.directory('paper_snp',i)/'point_P_counts.tsv',sep='\t') for i in range(1,7)]).to_csv(
            H.ROOT/'results/paper_SNP_P_counts.tsv',sep='\t',index=False)
        pd.concat([pd.read_csv(H.directory('paper_snp',i)/'normalization_comparison.tsv',sep='\t') for i in range(1,7)]).to_csv(
            H.ROOT/'results/paper_SNP_normalization_comparison.tsv',sep='\t',index=False)
        pd.concat([pd.read_csv(H.directory('paper_demo',i)/'point_P_counts.tsv',sep='\t') for i in [1,2]]).to_csv(
            H.ROOT/'results/author_example_P_counts.tsv',sep='\t',index=False)
        H.write(H.ROOT/'results/paper_SNP_completion.json',status)
    return complete

if __name__=='__main__':
    mode=sys.argv[1]
    if mode in ['launch','monitor']:
        start=time.time();successor=None
        while not H.stopped():
            with (H.ROOT/'design/paper_SNP_controller.lock').open('a') as lock:
                fcntl.flock(lock,fcntl.LOCK_EX)
                complete=tick()
            if complete:break
            if mode=='launch':print('Monitor',H.launch_monitor());break
            if successor is None and os.environ.get('SLURM_JOB_ID'):successor=H.launch_monitor(after=os.environ['SLURM_JOB_ID'])
            if time.time()-start>22*3600:break
            time.sleep(60)
    else:
        i=int(sys.argv[2]);out=H.directory(mode,i);out.mkdir(parents=True,exist_ok=True)
        with (out/'writer.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            if not H.done(mode,i):globals()[mode](i)
