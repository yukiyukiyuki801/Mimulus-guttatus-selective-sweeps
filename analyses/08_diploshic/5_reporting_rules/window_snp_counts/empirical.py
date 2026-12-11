"""Exact physical50kb H12/G12 windows from existing empirical VCFs.

H: existing Beagle-imputed phase. G: original called genotypes, complete
focal-group sites, as in the previous10kb analysis. The window step is10kb;
overlapping windows are not independent events. No simulated data are made.
"""
from pathlib import Path
import gzip
import json
import subprocess
import sys
import numpy as np
import pandas as pd
import resource_helpers as H

R,B=H.ROOT,H.B


def compute(matrix):
    _,counts=np.unique(np.ascontiguousarray(matrix.T),axis=0,return_counts=True)
    p=np.sort(counts/counts.sum())[::-1];h1=float(np.sum(p*p));p2=p[1] if len(p)>1 else 0.
    return float((p[0]+p2)**2+np.sum(p[2:]**2)),float((h1-p[0]**2)/h1)


def mask_prefix(chrom,length):
    p=B/f'smcpp_runs/smcpp_six_focal_variant_mask/mask/by_chr/six_focal.{chrom}.snpable_plus_failed_variants.mask.bed.gz'
    mask=np.ones(length,bool);last=0
    with gzip.open(p,'rt') as handle:
        for line in handle:
            if not line.strip() or line.startswith('#'):continue
            cc,start,end=line.split()[:3];start,end=int(start),int(end)
            assert cc==chrom and last<=start<end<=length
            mask[start:end]=False;last=end
    return mask,np.r_[0,np.cumsum(mask,dtype=np.int64)]


def load(vcf,tag,bcftools,samples,out):
    cmd=[bcftools,'query','-f','%POS\t%REF\t%ALT[\t%GT]\n',str(vcf)]
    buf=bytearray();pos=[];raw=0;skipped=0
    with (out/f'{tag}_bcftools.log').open('w') as log:
        proc=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=log,text=True)
        for line in proc.stdout:
            raw+=1;f=line.rstrip('\n').split('\t')
            if len(f[1])!=1 or len(f[2])!=1 or f[1] not in 'ACGT' or f[2] not in 'ACGT':
                skipped+=1;continue
            gt=f[3:];assert len(gt)==len(samples)
            if any(len(x)!=3 for x in gt):
                skipped+=1;continue
            a=np.frombuffer(''.join(gt).encode(),np.uint8).reshape(len(samples),3)
            if tag=='H':
                if np.any(a[:,1]!=ord('|')) or not np.isin(a[:,[0,2]],[48,49]).all():
                    skipped+=1;continue
                buf.extend(np.packbits((a[:,[0,2]]-48).reshape(-1)).tobytes())
            else:
                if not np.isin(a[:,[0,2]],[46,48,49]).all():
                    skipped+=1;continue
                missing=(a[:,0]==46)|(a[:,2]==46)
                dosage=((a[:,0]==49).astype(np.int8)+(a[:,2]==49)).astype(np.int8)
                dosage[missing]=-1;buf.extend(dosage.tobytes())
            pos.append(int(f[0])-1)
        if proc.wait()!=0:raise RuntimeError('bcftools input read failed')
    if tag=='H':
        matrix=np.unpackbits(np.frombuffer(buf,np.uint8).reshape(len(pos),-1),axis=1)[:,:2*len(samples)]
    else:
        matrix=np.frombuffer(buf,np.int8).reshape(len(pos),len(samples))
    H.write(out/f'{tag}_input_QA.json',dict(raw=raw,retained=len(pos),skipped=skipped,
        samples=samples,source=str(vcf),no_new_phasing=True,missing_calls_not_imputed_by_this_worker=True))
    return np.asarray(pos,np.int64),matrix


def run(i):
    H.verify();chrom=f'Chr_{i:02d}';source=H.read(R/'design/empirical_inputs.json')[chrom]
    contract=H.read(R/'design/contract.json');groups=contract['groups'];bcftools=contract['bcftools']
    out=H.directory('empirical',i);out.mkdir(parents=True,exist_ok=True)
    membership=dict(x.split()[:2] for x in (B/'selection_scans/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv').read_text().splitlines() if x.strip())
    mask,prefix=mask_prefix(chrom,source['length'])
    for tag,key in [('H','phased_vcf'),('G','called_vcf')]:
        if (out/f'{tag}_complete.json').exists():continue
        p=Path(source[key]);identity=source[key+'_identity'];s=p.stat()
        assert s.st_size==identity['size'] and s.st_mtime_ns==identity['mtime_ns'],('Input changed',p)
        samples=subprocess.check_output([bcftools,'query','-l',str(p)],text=True).splitlines()
        pos,matrix=load(p,tag,bcftools,samples,out)
        assert len(pos) and np.all(np.diff(pos)>0) and pos.max()<len(mask)
        keep=mask[pos];pos,matrix=pos[keep],matrix[keep]
        for group in groups:
            ids=[j for j,s in enumerate(samples) if membership.get(s)==group]
            n=H.read(R/f'inputs/configs/{group}.json')['contract']['sample_diploids']
            assert len(ids)==n,(group,len(ids),n)
            columns=[2*j+k for j in ids for k in [0,1]] if tag=='H' else ids
            a=matrix[:,columns];pp=pos
            if tag=='G':
                good=(a>=0).all(1);a,pp=a[good],pp[good]
            total=a.sum(1);max_ac=a.shape[1]*(1 if tag=='H' else 2)
            good=(total>0)&(total<max_ac);a,pp=a[good],pp[good]
            rows=[]
            for start in range(0,source['length']-50000+1,10000):
                end=start+50000;left,right=np.searchsorted(pp,[start,end]);snps=int(right-left)
                callable_bp=int(prefix[end]-prefix[start]);fraction=callable_bp/50000
                x,y=compute(a[left:right]) if snps>=2 else (None,None)
                eligible=bool(snps>=2 and fraction>=.3)
                rows.append(dict(chrom=chrom,start=start,end=end,stat=tag,S=snps,
                    X12=x if eligible else None,X2X1=y if eligible else None,
                    raw_X12=x,raw_X2X1=y,callable_bp=callable_bp,callable_fraction=fraction,
                    scorable=eligible,low_SNP_lt40=snps<40,low_SNP_lt100=snps<100))
            pd.DataFrame(rows).to_csv(out/f'{group}_{tag}.tsv.gz',sep='\t',index=False)
        del matrix
        H.write(out/f'{tag}_complete.json',dict(state='complete',chrom=chrom,stat=tag))
    for group in groups:
        data=pd.concat([pd.read_csv(out/f'{group}_{tag}.tsv.gz',sep='\t') for tag in ['H','G']],ignore_index=True)
        data.to_csv(R/'inputs/real'/f'{group}_{chrom}.tsv.gz',sep='\t',index=False)
    H.write(out/'completion.json',dict(state='complete',chrom=chrom,width_bp=50000,step_bp=10000,
            sources=source,simulations_generated=0,old_10kb_thresholds_not_used=True))


if __name__=='__main__':run(int(sys.argv[1]))
