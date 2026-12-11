"""Stream original observed all-sites genotypes into unmodified pixy2.2.4.

Only data selection/streaming and provenance are custom. Native functions supply
the five estimators. No unlisted/invariant genotype is synthesized.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/"pixy_2.2.4"))
sys.path.insert(0,str(Path(__file__).resolve().parent/"runtime_vendor"))
import collections,csv,gzip,hashlib,itertools,json,math,os,sys,time,fcntl
import numpy as np
import pandas as pd
import cyvcf2,allel
import pixy.calc as calc
from pixy.enums import FSTEstimator
from dataclasses import asdict
ROOT=Path(__file__).resolve().parents[1];B=ROOT.parents[1]
GROUPS=['coast_anc_node997','coast_der_node1057','north_anc_node672','north_der_node968','south_anc_node1145_noSCH','south_der_node1194']
PAIRS=list(itertools.combinations(GROUPS,2))

def read(p):return json.loads(Path(p).read_text())
def write(p,d):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+f'.{os.getpid()}.tmp')
    t.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n');t.replace(p)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def scalar(v):
    if isinstance(v,str):return None if v=='NA' else v
    if isinstance(v,(int,np.integer)):return int(v)
    if v is None:return None
    v=float(v);return v if math.isfinite(v) else None
def clean(d):return {k:scalar(v) for k,v in d.items()}
def groups():
    f=B/'selection_scans/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv'
    a=[x.rstrip().split('\t')[:2] for x in f.open() if x.strip()]
    assert len(a)==131 and len(set(x[0] for x in a))==131
    return a
def load_mask(chrom,length):
    p=B/f'smcpp_runs/smcpp_six_focal_variant_mask/mask/by_chr/six_focal.{chrom}.snpable_plus_failed_variants.mask.bed.gz'
    z=pd.read_csv(p,sep='\t',header=None,names=['chrom','start','end'])
    assert set(z.chrom)=={chrom};a=z[['start','end']].to_numpy(dtype=np.int64)
    assert np.all(a[1:,0]>=a[:-1,1]) and np.all(a[:,1]>a[:,0])
    assert a[:,0].min()>=0 and a[:,1].max()<=length
    # One boolean per base is ~20–50MB/chrom and avoids per-record interval scans.
    available=np.ones(length,dtype=bool)
    for s,e in a:available[s:e]=False
    return available,p
def policy():return read(ROOT/'design/contract.json')
def verify():
    for p,h in read(ROOT/'design/source_hashes.json').items():assert sha(p)==h,('Frozen source changed',p)

def merge_observed_duplicate(old,new,blocked):
    """Union compatible OBSERVED diploid calls; sticky conflicts stay missing.

    Applies only within an identical REF/ALT allele frame (ALT-dot plus a single
    SNP ALT is also compatible because both use0=REF). No missing call is inferred.
    """
    a=(old>=0).all(axis=1);b=(new>=0).all(axis=1)
    conflict=a&b&(old.sum(axis=1)!=new.sum(axis=1))
    take=(~a)&b&(~blocked);old[take]=new[take]
    blocked|=conflict;old[blocked]=-1
    return old,blocked,int(conflict.sum()),int(take.sum())

def pbs_rows(raw,counts,index,base):
    triads=list(csv.DictReader((B/'selection_scans/pbs_window_scan_comparisons.tsv').open(),delimiter='\t'));out=[]
    for tri in triads:
        names=[tri[k] for k in ('focal','comparison','reference')]
        joint=np.ones(len(raw),bool)
        for g in names:joint&=counts[g]>0
        rec=dict(base,pbs_id=tri['pbs_id'],focal=names[0],comparison=names[1],reference=names[2],triad_observed_sites=int(joint.sum()))
        ts=[];reasons=[]
        for j,(g1,g2) in enumerate(itertools.combinations(names,2)):
            inds=index[g1]+index[g2];a=raw[joint].take(inds,axis=1);n1=len(index[g1]);num=den=fst=None
            if len(a):
                ff=calc.calc_fst(a,[list(range(n1)),list(range(n1,len(inds)))],FSTEstimator.HUDSON)
                num=scalar(ff.a);den=scalar(ff.b);fst=num/den if den is not None and den>0 else None
            rec.update({f'pair{j+1}_fst':fst,f'pair{j+1}_num':num,f'pair{j+1}_den':den})
            if fst is None:t=None;reasons.append(f'pair{j+1}_no_FST_denominator')
            elif fst>=1:t=None;reasons.append(f'pair{j+1}_infinite_log_distance')
            else:t=-math.log1p(-max(0.,fst))
            ts.append(t)
        if all(t is not None for t in ts):
            x,y,z=ts;rec.update(pbs_focal=(x+y-z)/2,pbs_comparison=(x+z-y)/2,pbs_reference=(y+z-x)/2)
        else:rec.update(pbs_focal=None,pbs_comparison=None,pbs_reference=None)
        rec['reason']=';'.join(reasons);rec['PBS_negative_FST_transform']='max(0,rawFST)onlyfordistance;rawestimatesretained'
        rec['pass_primary']=rec['mask_pass30'] and rec['full_width'] and not reasons
        out.append(rec)
    return out

def summarize(gt,positions,chrom,start,end,mask_bp,index):
    raw=allel.GenotypeArray(gt);base=dict(chrom=chrom,start0=start,end0=end,physical_bp=end-start,
        mask_callable_bp=mask_bp,mask_callable_fraction=mask_bp/(end-start),full_width=(end-start==25000),
        mask_pass30=mask_bp>=(end-start)*.30,mask_pass40=mask_bp>=(end-start)*.40,
        source_records_in_mask=len(gt),observed_invariant_records=int(np.sum(np.all(np.asarray(gt)<=0,axis=(1,2)))))
    rr=[];pr=[];bygroup={};counts={}
    for g in GROUPS:
        a=raw.take(index[g],axis=1);bygroup[g]=a
        called=a.is_called().sum(axis=1);n=called*2
        ac=a.count_alleles(max_allele=1);seg=ac.is_segregating();counts[g]=called
        rec=dict(base,group=g,n_diploids=len(index[g]),observed_sites=int((n>0).sum()),
            sites_called_ge50pct=int((called>=math.ceil(len(index[g])*.5)).sum()),
            sites_called_ge80pct=int((called>=math.ceil(len(index[g])*.8)).sum()),
            segregating_sites=int(seg.sum()),segregating_sites_ge50pct=int((seg&(called>=math.ceil(len(index[g])*.5))).sum()),
            segregating_sites_ge80pct=int((seg&(called>=math.ceil(len(index[g])*.8))).sum()),
            total_called_chromosomes=int(n.sum()),
            mean_called_fraction_at_observed_sites=float(called[n>0].mean()/len(index[g])) if (n>0).any() else None)
        if len(gt) and (n>0).any():
            pi=calc.calc_pi(a);tw=calc.calc_watterson_theta(a);td=calc.calc_tajima_d(a)
            rec.update(pi=scalar(pi.avg_pi),pi_count_diffs=scalar(pi.total_diffs),pi_count_comparisons=scalar(pi.total_comps),pi_count_missing=scalar(pi.total_missing),
                theta_w=scalar(tw.avg_theta),theta_w_raw=scalar(tw.raw_theta),theta_w_observed_sites=tw.num_sites,
                tajimas_d=scalar(td.tajima_d),tajima_raw_pi=scalar(td.raw_pi),tajima_raw_theta=scalar(td.watterson_theta),
                tajima_stdev=scalar(td.d_stdev),tajima_nsum=td.total_allele_count,tajima_mutations=td.num_mutations,tajima_sites=td.num_sites)
        else:rec.update({k:None for k in ('pi','theta_w','tajimas_d')})
        rec['observed_callable_fraction']=rec['observed_sites']/(end-start)
        rec['observed_over_mask_callable']=rec['observed_sites']/mask_bp if mask_bp else None
        rec['information_flag']='no_observed_genotypes' if rec['observed_sites']==0 else 'lt10_segregating_SNPs' if rec['segregating_sites_ge50pct']<10 else 'lt50_segregating_SNPs' if rec['segregating_sites_ge50pct']<50 else ''
        rec['pass_primary']=rec['mask_pass30'] and rec['full_width'] and rec['observed_sites']>0
        rr.append(rec)
    for g1,g2 in PAIRS:
        a,b=bygroup[g1],bygroup[g2];joint=(counts[g1]>0)&(counts[g2]>0)
        d=dict(base,group1=g1,group2=g2,joint_observed_sites=int(joint.sum()),
               joint_sites_called_ge50pct=int(((counts[g1]>=math.ceil(len(index[g1])*.5))&(counts[g2]>=math.ceil(len(index[g2])*.5))).sum()))
        if len(gt):
            xy=calc.calc_dxy(a,b)
            # Do not demand within-group polymorphism: fixed differences are informative.
            combined=allel.GenotypeArray(np.concatenate([a,b],axis=1));n1=a.shape[1]
            ff=calc.calc_fst(combined,[list(range(n1)),list(range(n1,n1+b.shape[1]))],FSTEstimator.HUDSON)
            den=scalar(ff.b);num=scalar(ff.a)
            # Preserve the estimator-component ratio even in the rare case where
            # the author's summary guard labels a finite negative estimate NA.
            fst=num/den if den is not None and den>0 and num is not None else None
            ac1=a.count_alleles(max_allele=1);ac2=b.count_alleles(max_allele=1)
            _,dd=allel.hudson_fst(ac1,ac2)
            d.update(dxy=scalar(xy.avg_dxy),dxy_count_diffs=scalar(xy.total_diffs),dxy_count_comparisons=scalar(xy.total_comps),
                dxy_count_missing=scalar(xy.total_missing),fst=fst,hudson_num=num,hudson_den=den,
                hudson_informative_sites=int((np.isfinite(dd)&(dd>0)).sum()),native_fst=scalar(ff.fst))
        else:d.update({k:None for k in ('dxy','fst','hudson_num','hudson_den')})
        d['pass_primary']=d['mask_pass30'] and d['full_width'] and d['joint_observed_sites']>0
        d['joint_observed_callable_fraction']=d['joint_observed_sites']/(end-start)
        pr.append(d)
    return rr,pr

def run(i,stop=None,output=None):
    verify();assert not (ROOT/'design/USER_STOPPED.json').exists(),'User stopped'
    chrom=f'Chr_{i:02d}';out=Path(output) if output else ROOT/'runs'/f'chrom_{i:04d}'
    out.mkdir(parents=True,exist_ok=True)
    with (out/'writer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if (out/'completion.json').exists():return
        begin=time.time();cfg=policy();src=Path(cfg['source_vcf']);samples=[s for s,g in groups()]
        v=cyvcf2.VCF(str(src),samples=samples,threads=1,strict_gt=True)
        assert set(v.samples)==set(samples);mp=dict(groups());index={g:[j for j,s in enumerate(v.samples) if mp[s]==g] for g in GROUPS}
        lengths=dict(zip(v.seqnames,v.seqlens));length=int(lengths[chrom]);available,mask=load_mask(chrom,length)
        nwin=math.ceil(length/25000);stats=collections.Counter();gt=[];positions=[];current=0;lastpos=-1;lastframe=None;blocked=np.zeros(len(samples),bool)
        while (out/f'window_{current:05d}.json').exists():current+=1
        if (out/'progress.json').exists():stats.update(read(out/'progress.json')['counters'])
        manifest=dict(source=str(src),resolved_source=str(src.resolve()),source_size=src.stat().st_size,source_mtime_ns=src.stat().st_mtime_ns,
            chrom=chrom,length=length,mask=str(mask),mask_sha256=sha(mask),sample_order=v.samples,group_indices=index,
            full_group_membership=groups(),pixy_version='2.2.4',pixy_tag_commit=cfg['pixy_commit'],per_group_invariant_genotypes_observed=True,
            fill_unlisted_as_reference=False,GT_mask='DP<3 or partial/invalid GT -> both alleles missing',new_window_filter='mask>=30%; counts retained for every window')
        write(out/'input_manifest.json',manifest)
        limit=stop or length
        def flush(win):
            nonlocal gt,positions
            start=win*25000;end=min(start+25000,length);p=out/f'window_{win:05d}.json'
            if not p.exists():
                a=np.stack(gt) if gt else np.empty((0,len(samples),2),dtype=np.int8)
                rr,pr=summarize(a,np.array(positions),chrom,start,end,int(available[start:end].sum()),index)
                counts={g:(a[:,index[g],:]>=0).all(axis=2).sum(axis=1) for g in GROUPS}
                pb=pbs_rows(allel.GenotypeArray(a),counts,index,{k:rr[0][k] for k in ('chrom','start0','end0','physical_bp','mask_callable_bp','mask_callable_fraction','full_width','mask_pass30','mask_pass40')})
                write(p,dict(group=rr,pair=pr,pbs=pb))
            gt=[];positions=[]
            write(out/'progress.json',dict(chrom=chrom,last_complete_window=win,total_windows=nwin,counters=dict(stats),heartbeat=time.time(),elapsed=time.time()-begin))
        for rec in v(f'{chrom}:{current*25000+1}-{limit}') if current*25000<limit else []:
            p0=rec.POS-1
            if p0<current*25000:continue
            win=p0//25000
            while current<win:flush(current);current+=1
            stats['source_records']+=1
            if p0==lastpos:stats['duplicate_source_positions']+=1
            lastpos=p0
            if not available[p0]:stats['masked_records']+=1;continue
            alt=rec.ALT
            invariant=not alt or alt==[None] or alt==['.']
            valid_snp=len(rec.REF)==1 and rec.REF in 'ACGT' and len(alt)==1 and alt[0] is not None and len(alt[0])==1 and alt[0] in 'ACGT'
            if not (len(rec.REF)==1 and rec.REF in 'ACGT' and (invariant or valid_snp)):
                stats['noncanonical_excluded']+=1;continue
            a=np.asarray(rec.genotypes,dtype=np.int8)[:,:2]
            assert a.shape==(len(samples),2)
            dp=rec.format('DP')
            if dp is None:a[:]=-1;stats['records_missing_DP']+=1
            else:
                dp=np.asarray(dp).reshape((len(samples),-1))[:,0]
                bad=(a<0).any(axis=1)|(a>1).any(axis=1)|(dp<3)
                a[bad]=-1
            if invariant:assert np.all((a==-1)|(a==0)),('Nonreference GT on ALT-dot site',rec.POS)
            frame=(rec.REF,None if invariant else alt[0])
            if positions and p0==positions[-1]:
                assert frame[0]==lastframe[0] and (frame[1] is None or lastframe[1] is None or frame[1]==lastframe[1]),('Duplicate incompatiblealleles',chrom,rec.POS)
                #A reference-only source row can overlap a called SNP record.
                #The SNP row is the authoritative allele frame at that position:
                #preserve its ORIGINAL called and missing states, matching the
                #independently validated variant input. Never erase true variant
                #calls or fill its missing genotypes from an ALT-dot shadow row.
                if lastframe[1] is None and frame[1] is not None:
                    gt[-1]=a.copy();blocked=np.zeros(len(samples),bool);lastframe=frame
                    stats['reference_shadow_records_at_SNP_positions']+=1
                    stats['invariant_records_retained']-=1;stats['biallelic_SNP_records_retained']+=1
                    continue
                if lastframe[1] is not None and frame[1] is None:
                    stats['reference_shadow_records_at_SNP_positions']+=1
                    continue
                gt[-1],blocked,conflict,filled=merge_observed_duplicate(gt[-1],a,blocked)
                stats['duplicate_canonical_records_coalesced']+=1;stats['duplicate_conflicting_diploid_calls_masked']+=conflict
                stats['duplicate_new_observed_diploid_calls_recovered']+=filled
                if lastframe[1] is None:lastframe=frame
                continue
            gt.append(a.copy());positions.append(p0)
            lastframe=frame;blocked=np.zeros(len(samples),bool)
            stats['canonical_records_retained']+=1;stats['invariant_records_retained' if invariant else 'biallelic_SNP_records_retained']+=1
        endwin=min(nwin,math.ceil(limit/25000))
        while current<endwin:flush(current);current+=1
        v.close()
        # Every final artifact is explicit about any absent invariant records.
        assert stats['invariant_records_retained']>0,'No invariant records observed; do not estimate absolute diversity'
        for key,filename in [('group','group_stats_25kb.tsv.gz'),('pair','pair_stats_25kb.tsv.gz'),('pbs','pbs_stats_25kb.tsv.gz')]:
            rows=[]
            for win in range(endwin):rows+=read(out/f'window_{win:05d}.json')[key]
            pd.DataFrame(rows).to_csv(out/filename,sep='\t',index=False,na_rep='NA')
        write(out/'completion.json',dict(state='bounded_check_complete' if stop else 'complete',chrom=chrom,windows=endwin,
            counters=dict(stats),seconds=time.time()-begin,manifest_sha256=sha(out/'input_manifest.json'),source_unchanged=src.stat().st_mtime_ns==manifest['source_mtime_ns']))

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('index',type=int);p.add_argument('--stop',type=int);p.add_argument('--output');a=p.parse_args();run(a.index,a.stop,a.output)
