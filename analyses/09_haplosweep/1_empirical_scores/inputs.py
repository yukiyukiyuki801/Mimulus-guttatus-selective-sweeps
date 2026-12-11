"""Polarize the saved all131 phases; audit every50kb target before scan decisions."""
from pathlib import Path
import subprocess,time
import numpy as np
import pandas as pd
import resource_helpers as H

CACHE=H.B/'selection_scans/geographic_pooling_H12_SF2_20261122/runs'
EXE=H.read(H.B/'selection_scans/h12_discoal_fixed50kb_20261120/design/contract.json')['bcftools']

def query(path,fmt,log):
    with log.open('w') as f:
        p=subprocess.Popen([EXE,'query','-f',fmt,str(path)],stdout=subprocess.PIPE,stderr=f,text=True)
        for line in p.stdout:yield line.rstrip('\n').split('\t')
        if p.wait()!=0:raise RuntimeError('bcftools query failed: '+str(path))

def prep(i):
    H.verify();chrom=f'Chr_{i:02d}';out=H.directory('prep',i);out.mkdir(parents=True,exist_ok=True)
    source=H.read(H.ROOT/'design/empirical_inputs.json')[chrom];L=source['length']
    a=np.zeros(L,np.uint8);porch=Path(H.read(H.ROOT/'design/porch_inputs.json')[chrom]);count=0
    for f in query(porch,'%POS\t%REF\t%ALT[\t%GT]\n',out/'porch_query.log'):
        gt=f[3].replace('|','/').split('/')
        if len(gt)!=2 or gt[0]!=gt[1] or not gt[0].isdigit():continue
        k=int(gt[0]);alleles=[f[1]]+f[2].split(',')
        if k<len(alleles) and alleles[k] in ['A','C','G','T']:a[int(f[0])-1]=ord(alleles[k]);count+=1
    ref=np.zeros(L,np.uint8);alt=np.zeros(L,np.uint8)
    for f in query(source['phased_vcf'],'%POS\t%REF\t%ALT\n',out/'phase_alleles.log'):
        if len(f[1])==len(f[2])==1 and f[1] in 'ACGT' and f[2] in 'ACGT':
            j=int(f[0])-1;ref[j]=ord(f[1]);alt[j]=ord(f[2])
    with np.load(CACHE/f'empirical_{i:04d}/H.npz') as z:
        pos=z['positions'];packed=z['haplotypes_packed'];names=z['sample_names'];columns=int(z['haplotype_columns'])
    assert (ref[pos]>0).all() and (alt[pos]>0).all()
    ancestral=a[pos];known=(ancestral>0)&((ancestral==ref[pos])|(ancestral==alt[pos]));flipped=ancestral==alt[pos]
    pp=pos[known];hh=packed[known].copy();ff=flipped[known];hh[ff]^=255
    np.savez_compressed(out/'polarized.npz',positions=pp,haplotypes_packed=hh,sample_names=names,
        haplotype_columns=columns,ancestral=ancestral[known],derived=np.where(ff,ref[pos[known]],alt[pos[known]]),flipped=ff)
    with np.load(CACHE/f'empirical_{i:04d}/mask.npz') as z:
        mask=np.unpackbits(z['mask_packed'])[:L].astype(bool)
    np.savez_compressed(out/'masks.npz',length=L,ancestry_called_packed=np.packbits(a>0),callable_packed=np.packbits(mask))
    prefix=np.r_[0,np.cumsum(mask,dtype=np.int32)];aprefix=np.r_[0,np.cumsum(mask&(a>0),dtype=np.int32)]
    members=H.read(H.ROOT/'design/members.json');rows=[]
    for group,wanted in members.items():
        ids=[list(names).index(n) for n in wanted];cols=np.ravel([[2*j,2*j+1] for j in ids])
        hp=((hh[:,cols//8]>>(7-cols%8))&1).astype(np.int8);N=hp.shape[1];ac=hp.sum(1)
        seg=(ac>0)&(ac<N);gp=pp[seg];ac=ac[seg]
        eligible_core=(ac/N>=.05)&(ac/N<=.95)&(ac>=2)&(N-ac>=2)
        for start in range(0,L-50000+1,50000):
            end=start+50000;cl=max(0,start-250000);cr=min(L,end+250000)
            lo,hi=np.searchsorted(gp,[start,end]);left,right=np.searchsorted(gp,[cl,cr])
            candidates=np.arange(lo,hi)[eligible_core[lo:hi]]
            row=dict(group=group,chrom=chrom,start0=start,end0=end,S=int(hi-lo),context_S=int(right-left),
                callable_fraction=float((prefix[end]-prefix[start])/50000),
                callable_and_ancestry_fraction=float((aprefix[end]-aprefix[start])/50000),
                full_context=bool(start>=250000 and end+250000<=L),MAF_eligible_cores=len(candidates),
                callable_eligible=bool((prefix[end]-prefix[start])>=15000))
            for radius in [100,200,400]:
                good=(candidates-left>=radius)&(right-1-candidates>=radius)
                row[f'cores_w{radius}']=int(good.sum())
            rows.append(row)
    pd.DataFrame(rows).to_csv(out/'availability.tsv.gz',sep='\t',index=False)
    H.write(out/'completion.json',dict(state='complete',chrom=chrom,old_phase_SNPs=len(pos),polarized_SNPs=len(pp),
        unknown_or_incompatible=int((~known).sum()),flipped=int(ff.sum()),homozygous_Porch_records=count,
        samples=list(names),source_phase_identity=dict(path=source['phased_vcf'],size=Path(source['phased_vcf']).stat().st_size),
        source_Porch_identity=dict(path=str(porch),size=porch.stat().st_size),no_new_genetic_or_phasing_data=True,time=time.time()))

def group_input(group,chrom):
    folder=H.directory('prep',int(chrom[-2:]));wanted=H.read(H.ROOT/'design/members.json')[group]
    with np.load(folder/'polarized.npz') as z:
        names=list(z['sample_names']);ids=[names.index(n) for n in wanted];cols=np.ravel([[2*j,2*j+1] for j in ids])
        pp=z['positions'];hh=z['haplotypes_packed'];hp=((hh[:,cols//8]>>(7-cols%8))&1).astype(np.int8)
    ac=hp.sum(1);seg=(ac>0)&(ac<hp.shape[1]);return pp[seg],hp[seg]

def donor_masks(chrom,start):
    with np.load(H.directory('prep',int(chrom[-2:]))/'masks.npz') as z:
        L=int(z['length']);known=np.unpackbits(z['ancestry_called_packed'])[:L].astype(bool)
    return known[start:start+550000]
