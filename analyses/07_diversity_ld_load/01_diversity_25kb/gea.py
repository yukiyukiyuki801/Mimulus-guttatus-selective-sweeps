"""Reaggregate frozen BayPass55 MAF05 scores with the native author WZA."""
from pathlib import Path
import csv,itertools,json,math,sys,importlib.util,hashlib,time,gzip,os,ast,types
import numpy as np,pandas as pd
from scipy.stats import rankdata
ROOT=Path(__file__).resolve().parents[1];B=ROOT.parents[1];sys.path.insert(0,str(ROOT/'software'))
import resource_helpers as h
#The published script invokes main() unconditionally at import. Load its exact
#imports/functions without invoking the standalone CLI; all function ASTs stay
#identical to the frozen author source, including weighting and calibration.
tree=ast.parse((ROOT/'software/author_WZA.py').read_text())
tree.body=[x for x in tree.body if isinstance(x,(ast.Import,ast.ImportFrom,ast.FunctionDef,ast.AsyncFunctionDef))]
author=types.ModuleType('author_WZA');exec(compile(tree,str(ROOT/'software/author_WZA.py'),'exec'),author.__dict__)

def bh(x):
    a=np.asarray(x,float);out=np.full(len(a),np.nan);ix=np.flatnonzero(np.isfinite(a));order=ix[np.argsort(a[ix])]
    if len(order):out[order]=np.minimum(1,np.minimum.accumulate((a[order]*len(order)/np.arange(1,len(order)+1))[::-1])[::-1])
    return out

def main():
    h.verify();assert not h.stopped();dest=ROOT/'runs/gea_0001';dest.mkdir(parents=True,exist_ok=True)
    if (dest/'completion.json').exists():return
    source=B/'gea_baypass_55pop_maf05_is';prefix=source/'baypass_inputs/gea55_genomewide_filtered_snps_maf05'
    maf_path=dest/'matched_allele_frequency_weights.tsv.gz'
    if not maf_path.exists():
        tmp=maf_path.with_name(maf_path.name+'.tmp')
        with Path(str(prefix)+'.baypass.geno').open() as f,Path(str(prefix)+'.snp_index.tsv').open() as ix,gzip.open(tmp,'wt') as out:
            reader=csv.DictReader(ix,delimiter='\t')
            writer=csv.DictWriter(out,fieldnames=['chrom','position1','SNPID','A1','A2','pbar','MAF','pooled_MAF','observed_pops'],delimiter='\t',lineterminator='\n');writer.writeheader()
            for i,(gl,rr) in enumerate(itertools.zip_longest(f,reader),1):
                assert gl is not None and rr is not None,'GEA index/countlength mismatch'
                a=np.fromstring(gl,sep=' ',dtype=np.int64);assert len(a)==110
                tot=a[0::2]+a[1::2];observed=tot>0;p=float(np.mean(a[0::2][observed]/tot[observed]))
                pooled=min(a[0::2].sum(),a[1::2].sum())/a.sum();assert pooled>=.05-1e-12
                writer.writerow(dict(chrom=rr['CHR'],position1=int(rr['POS']),SNPID=rr['SNPID'],A1=rr['A1'],A2=rr['A2'],pbar=p,MAF=min(p,1-p),pooled_MAF=pooled,observed_pops=int(observed.sum())))
        tmp.replace(maf_path)
    weights=pd.read_csv(maf_path,sep='\t',dtype={'chrom':'category','A1':'category','A2':'category'})
    assert not weights.duplicated(['chrom','position1']).any()
    qc=pd.read_csv(B/'selection_scans/window_size_qc_25_50kb_20261108/results/group_window_counts.tsv.gz',sep='\t')
    universe=qc[(qc.group=='coast_anc_node997')&(qc.window_bp_nominal==25000)].copy()
    universe=universe[['chrom','start0','end0','callable_bp','callable_fraction','physical_bp']]
    universe['master_pass30']=(universe.physical_bp==25000)&(universe.callable_fraction>=.3)
    tables=[];sourcefiles=[];excluded_contig_records=[]
    for pc in ['PC1','PC2','PC3']:
        path=source/f'merged/{pc}.merged_betai_reg.with_chrpos.tsv';s=pd.read_csv(path,sep='\t',usecols=['CHR','POS','SNPID','REF','ALT','BF(dB)'],dtype={'CHR':'category','REF':'category','ALT':'category'}).rename(columns={'CHR':'chrom','POS':'position1'})
        s=s.merge(weights,on=['chrom','position1','SNPID'],how='left',validate='one_to_one');assert s.MAF.notna().all()
        assert (s[['REF','ALT']].apply(lambda r:set(r),axis=1)==s[['A1','A2']].apply(lambda r:set(r),axis=1)).all(),'GEAalleleidentity mismatch'
        # New window integration uses the same physical exclusion as diversity.
        # Parent BayPass results stay frozen; only the reporting universe changes.
        from calculate import load_mask
        lengths=universe.groupby('chrom',observed=True).end0.max().to_dict()
        #The frozen BayPass panel includes unplaced scaffolds. This analysis has
        #an explicit14chromosome reporting grid; retain all parent scores but
        #record out-of-grid records instead of trying to load nonexistent masks.
        reporting=s.chrom.astype(str).isin(lengths)
        for chrom,n in s.loc[~reporting].groupby('chrom',observed=True).size().items():
            excluded_contig_records.append(dict(PC=pc,chrom=str(chrom),SNPs=int(n),reason='outside_frozen_14chromosome_reporting_grid'))
        s=s.loc[reporting].copy().reset_index(drop=True);assert len(s)>0
        keep=np.zeros(len(s),bool)
        for chrom,inds in s.groupby('chrom',observed=True).groups.items():
            available,_=load_mask(chrom,int(lengths[chrom]));jj=np.asarray(inds);pos=s.loc[jj,'position1'].to_numpy()-1
            keep[jj]=available[pos]
        s=s.loc[keep].copy()
        s['pVal']=rankdata(-s['BF(dB)'].to_numpy(),method='average')/(len(s)+1)
        s['start0']=((s.position1-1)//25000)*25000;s=s.merge(universe,on=['chrom','start0'],how='left',validate='many_to_one')
        out=[]
        for (chrom,start),z in s.groupby(['chrom','start0'],sort=False):
            first=z.iloc[0];n=len(z)
            # Preserve the existing GEA minimum5-SNP rule explicitly. It does not
            # remove low-SNP diversity rows or alter the parent BayPass result.
            zz=float(author.WZA(z.copy(),'pVal',MAF_filter=0.0)) if n>=5 else np.nan
            out.append(dict(chrom=chrom,start0=int(start),end0=int(first.end0),PC=pc,SNPs=n,Z=zz,
                callable_fraction=float(first.callable_fraction),master_pass30=bool(first.master_pass30),
                max_BF=float(z['BF(dB)'].max()),mean_BF=float(z['BF(dB)'].mean()),
                GEA_low_SNP_flag=n<5,score_is_empirical_BF_rank=True))
        out=pd.DataFrame(out);fit=out[out.master_pass30&out.Z.notna()].copy().reset_index(drop=True)
        assert len(fit)>=50,'Insufficient windowsforauthorSNPnumbercalibration'
        fit=author.adjust_WZA_with_spline(fit);assert 'Z_pVal' in fit
        out=out.merge(fit[['chrom','start0','Z_pVal']],on=['chrom','start0'],how='left',validate='one_to_one')
        out['approximate_qvalue_within_PC']=bh(out.Z_pVal)
        good=out.master_pass30&np.isfinite(out.Z_pVal)
        out['empirical_top1pct']=False;out.loc[good,'empirical_top1pct']=out.loc[good,'Z_pVal']<=out.loc[good,'Z_pVal'].quantile(.01)
        out['empirical_top5pct']=False;out.loc[good,'empirical_top5pct']=out.loc[good,'Z_pVal']<=out.loc[good,'Z_pVal'].quantile(.05)
        out['calibration_unavailable']=out.master_pass30&out.Z.notna()&out.Z_pVal.isna()
        out.to_csv(dest/f'{pc}.author_WZA_25kb.tsv',sep='\t',index=False,na_rep='NA');tables.append(out)
        sourcefiles.append(dict(path=str(path),size=path.stat().st_size,mtime_ns=path.stat().st_mtime_ns))
    pd.DataFrame(excluded_contig_records,columns=['PC','chrom','SNPs','reason']).to_csv(dest/'outside_reporting_contigs.tsv',sep='\t',index=False)
    allout=pd.concat(tables,ignore_index=True);allout['approximate_qvalue_across_PCs']=bh(allout.Z_pVal)
    allout.to_csv(dest/'all_PC_author_WZA_25kb.tsv.gz',sep='\t',index=False,na_rep='NA')
    h.write(dest/'completion.json',dict(state='complete',SNPs=len(weights),PCs=3,sourcefiles=sourcefiles,
        allele_weights_checked=True,MAF_rule='parent pooledMAF>=.05 unchanged;authorpbarmeanobservedpopulationfrequency',min_window_SNPs=5,
        author_sha256=h.digest(ROOT/'software/author_WZA.py'),score='empiricalrankofexistingBayPassBF—notnativepvalue',
        calibration='nativeauthorweightedZ+SNPnumberspline/polyimplementation',independently_calibrated_null_FDR=False,
        unavailable_calibrations=int(allout.calibration_unavailable.sum()),no_BayPass_refit=True,
        reporting_chromosomes=sorted(lengths),outside_reporting_SNP_records=sum(z['SNPs'] for z in excluded_contig_records),time=time.time()))

if __name__=='__main__':main()
