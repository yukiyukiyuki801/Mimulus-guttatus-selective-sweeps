from common import *
import collections, gzip, math
import numpy as np

def prepare():
    assert not (R/'design/prepared.json').exists()
    ds = [x for x in read(STAIRWAY/'design/datasets.json') if x['role'] == 'primary']
    fit = {x['id']:x for x in read(STAIRWAY/'design/fitsets.json')}
    pop = {(x['dataset'],x['sample']):x['population'] for x in table(STAIRWAY/'design/sample_population_assignments.tsv')}
    for d in ds:
        d.update(stairway_nseq=fit[d['id']]['nseq'], expected_L=fit[d['id']]['L'], seed=seed(d['id']))
        # Frozen selection, independent of heterozygosity or fitted demographic shape.
        ordered = sorted(d['samples'], key=lambda x: seed(d['id']+':DI:'+x['source']+':'+x['sample']))
        chosen = []; seen = set(); target = 3 if d['n_individuals'] > 5 else 2
        for x in ordered:
            label = pop[x['source'],x['sample']]
            if label and label not in seen:
                chosen.append(x); seen.add(label)
                if len(chosen) == target: break
        for x in ordered:
            if len(chosen) == target: break
            if x not in chosen: chosen.append(x)
        d['distinguished'] = chosen
    chroms = read(STAIRWAY/'design/chromosomes.json')
    write(R/'design/datasets.json', ds); write(R/'design/chromosomes.json', chroms)
    write(R/'design/sources.json', read(STAIRWAY/'design/sources.json'))
    identity = []
    paths = [STAIRWAY/f'design/{x}.json' for x in ['datasets','fitsets','chromosomes','sources','contract']]
    for c in chroms:
        for source in read(R/'design/sources.json'):
            for bi in range(math.ceil(c['length']/1e6)):
                paths.append(STAIRWAY/f'inputs/{source}/{c["chrom"]}/block_{bi:03d}.npz')
                paths.append(STAIRWAY/f'inputs/hist/{c["chrom"]}_{bi:03d}.npz')
    for p in sorted(set(paths)):
        s = p.stat(); identity.append(dict(path=str(p),size=s.st_size,mtime_ns=s.st_mtime_ns))
    write(R/'design/input_identity.json',identity)
    hashes = {str(p):sha(p) for p in paths if p.suffix=='.json'}
    write(R/'design/stairway_provenance_hashes.json', hashes)
    write(R/'design/contract.json',dict(
        scope=['six_focal_groups','three_full_clades','eligible_species'], primary_datasets=18,
        sites='EXACT Stairway primary retained fourfold positions from frozen dosage blocks; annotation+SNPable mask',
        callability='same source filters, genotype DP>=3, partial diploids missing, >=80% called individuals AND AN>=the corresponding Stairway primary projection',
        exposed_length='sum explicitly observed accepted variable+monomorphic fourfold positions; exact per-dataset equality to Stairway primary L',
        projection='No hypergeometric resampling in SMC++; all original samples used at the SAME retained site coordinates',
        spacing='Preserve original chromosome coordinates; all excluded/nonfourfold/absent positions encode missing (-1,0,0), never invariant',
        encoder='Native documented .smc format; fixture parity to native vcf2smc on fully explicit observed/missing VCF',
        mu=1.5e-8,generation_years=1,polarization_error=.5,distinguished='3 diploids for n>5;2 for n<=5;frozen hash draw,distinct documented populations where possible',
        all_members_undistinguished_except_current_DI=True,cores=30,knots=15,em_iterations=20,window_size=1,
        thinning=1,regularization_penalty=6.0,recombination='estimated natively;not inherited from other analyses',
        timepoints='native data-adaptive defaults',bootstrap_replicates=0,
        uncertainty='point histories only; DI sensitivity is not a confidence interval',
        cautions=['fourfold linked selection/codon bias possible','sparse observation limits linked information','pooled structured groups estimate panmictic approximations','common species mutation/year scaling is assumed'],
        sources=['https://github.com/popgenmethods/smcpp','https://doi.org/10.1038/ng.3748','https://doi.org/10.1093/gbe/evaf066'],
        runtime_recovery='same case, DI, inputs and native seed;raise only exhausted resource;no artificial array cap'))
    write(R/'design/cases.json',[dict(id=i+1,stage='encode',key='encode_'+c['chrom'],task=c) for i,c in enumerate(chroms)])
    write(R/'design/prepared.json',dict(primary_datasets=len(ds),chromosome_encoders=len(chroms),reextraction_needed=False))

def observed(d, cache, orders):
    involved = sorted({s['source'] for s in d['samples']})
    x = cache[involved[0]]; pos = x['pos']; align = {involved[0]:np.arange(len(pos))}
    compat = np.ones(len(pos),bool)
    if len(involved)==2:
        y = cache[involved[1]]
        pos,ia,ib = np.intersect1d(x['pos'],y['pos'],assume_unique=True,return_indices=True)
        align = {involved[0]:ia,involved[1]:ib}; ar=x['alt'][ia];br=y['alt'][ib]
        compat=(x['ref'][ia]==y['ref'][ib]) & ((ar==b'.') | (br==b'.') | (ar==br))
    called=np.zeros(len(pos),np.int32);ac=called.copy();di=[]
    for source in involved:
        ix=[orders[source][s['sample']] for s in d['samples'] if s['source']==source]
        g=cache[source]['dosage'][align[source]][:,ix]
        called+=(g>=0).sum(1);ac+=np.maximum(g,0).sum(1)
    for sample in d['distinguished']:
        di.append(cache[sample['source']]['dosage'][align[sample['source']], orders[sample['source']][sample['sample']]])
    an=2*called;ok=compat & (called>=math.ceil(.8*d['n_individuals'])) & (an>=d['stairway_nseq'])
    return pos[ok],an[ok],ac[ok],np.array(di,dtype=np.int16)[:,ok]

def encode_rows(pos, a, b, n, lo, hi):
    """BED0 positions, exact full physical span, with unknown observations in gaps."""
    assert len(pos)==len(a)==len(b)==len(n)
    assert not len(pos) or (lo<=pos[0] and pos[-1]<hi and np.all(np.diff(pos)>0))
    left=np.r_[lo,pos+1];right=np.r_[pos,hi];spans=right-left
    # Interleave gap preceding each base, its observation, then trailing gap.
    rows=np.empty((2*len(pos)+1,4),np.int64);rows[::2]=np.c_[spans,np.full(len(spans),-1),np.zeros((len(spans),2),np.int64)]
    rows[1::2]=np.c_[np.ones(len(pos),np.int64),a,b,n];rows=rows[rows[:,0]>0]
    if len(rows)>1:
        first=np.r_[True,np.any(rows[1:,1:]!=rows[:-1,1:],axis=1)];idx=np.flatnonzero(first)
        lengths=np.add.reduceat(rows[:,0],idx);rows=rows[idx];rows[:,0]=lengths
    assert rows[:,0].sum()==hi-lo and np.all(rows[:,0]>0)
    return rows

def smc_header(d,dist_index):
    sid=lambda s:s['source']+'::'+s['sample']
    sample=d['distinguished'][dist_index];chosen=sid(sample)
    return dict(version='1.15.4',pids=[d['id']],dist=[[[chosen,0],[chosen,1]]],undist=[[[sid(s),h] for s in d['samples'] if s!=sample for h in (0,1)]])

def encode(chrom):
    datasets=read(R/'design/datasets.json');sources=read(R/'design/sources.json')
    orders={s:{sample:i for i,sample in enumerate(c['selected'])} for s,c in sources.items()}
    outputs={};audits=[];hashers={};coverage={}
    for d in datasets:
        for j in range(len(d['distinguished'])):
            dest=R/f'inputs/{d["id"]}/{chrom["chrom"]}.di{j+1}.smc.gz';dest.parent.mkdir(parents=True,exist_ok=True)
            fh=gzip.open(str(dest)+'.partial','wt',compresslevel=3)
            fh.write('# SMC++ '+json.dumps(smc_header(d,j))+'\n');outputs[d['id'],j]=(dest,fh)
            coverage[d['id'],j]=0
        hashers[d['id']]=hashlib.sha256()
    try:
        for bi in range(math.ceil(chrom['length']/1e6)):
            cache={}
            for source in sources:
                with np.load(STAIRWAY/f'inputs/{source}/{chrom["chrom"]}/block_{bi:03d}.npz') as z:cache[source]={k:z[k] for k in z.files}
            with np.load(STAIRWAY/f'inputs/hist/{chrom["chrom"]}_{bi:03d}.npz') as z:
                for d in datasets:
                    pos,an,ac,di=observed(d,cache,orders)
                    hist=z[d['id']+'_hist'];h=hist[hist[:,0]>=d['stairway_nseq']]
                    variable=int(((ac>0)&(ac<an)).sum());L=len(pos)
                    assert L==int(h[:,2].sum())
                    assert variable==int(h[(h[:,1]>0)&(h[:,1]<h[:,0]),2].sum())
                    actual=collections.Counter(zip(an.tolist(),ac.tolist()))
                    assert actual=={(int(a),int(b)):int(n) for a,b,n in h}
                    hashers[d['id']].update(pos.astype('<i4').tobytes())
                    audits.append(dict(dataset=d['id'],chrom=chrom['chrom'],block=bi,L=L,variable=variable,monomorphic=L-variable,full_AN_AC_histogram_matches_stairway=True))
                    lo=bi*1000000;hi=min(chrom['length'],lo+1000000)
                    for j,a0 in enumerate(di):
                        a=a0.copy();known=a>=0;n=an-2*known;b=ac-np.maximum(a,0)
                        fixed=(a==2)&(b==n);a[fixed]=0;b[fixed]=0
                        assert np.all((b>=0)&(b<=n))
                        rows=encode_rows(pos,a,b,n,lo,hi);np.savetxt(outputs[d['id'],j][1],rows,fmt='%d',delimiter=' ')
                        coverage[d['id'],j]+=int(known.sum())
            write(R/f'work/{chrom["chrom"]}.progress.json',dict(block=bi,blocks=math.ceil(chrom['length']/1e6)))
    finally:
        for dest,fh in outputs.values():fh.close()
    file_rows=[]
    for (name,j),(dest,_) in outputs.items():
        Path(str(dest)+'.partial').replace(dest)
        file_rows.append(dict(dataset=name,chrom=chrom['chrom'],distinguished_index=j+1,path=str(dest),sha256=sha(dest),physical_span=chrom['length'],distinguished_called_sites=coverage[name,j]))
    tsv(R/f'results/input_audits/{chrom["chrom"]}.tsv',audits)
    write(R/f'results/input_audits/{chrom["chrom"]}.json',dict(files=file_rows,site_position_hashes={k:v.hexdigest() for k,v in hashers.items()},full_histogram_parity=True))
    return dict(state='complete',chrom=chrom['chrom'],files=len(file_rows),stairway_histogram_parity=True)

def assemble():
    datasets=read(R/'design/datasets.json');chroms=read(R/'design/chromosomes.json');rows=[];files=[]
    for c in chroms:
        rows+=table(R/f'results/input_audits/{c["chrom"]}.tsv')
        files+=read(R/f'results/input_audits/{c["chrom"]}.json')['files']
    report=[]
    for d in datasets:
        a=[x for x in rows if x['dataset']==d['id']];L=sum(int(x['L']) for x in a);S=sum(int(x['variable']) for x in a)
        assert L==d['expected_L'];assert len(a)==sum(math.ceil(c['length']/1e6) for c in chroms)
        fs=[x for x in files if x['dataset']==d['id']]
        assert len(fs)==len(chroms)*len(d['distinguished'])
        report.append(dict(dataset=d['id'],n_individuals=d['n_individuals'],stairway_projection=d['stairway_nseq'],L=L,variable=S,monomorphic=L-S,variable_fraction=S/L,stairway_primary_L=d['expected_L'],exact_site_histogram_parity=True,n_distinguished=len(d['distinguished']),files=len(fs)))
    tsv(R/'results/input_summary.tsv',report);tsv(R/'results/input_files.tsv',files)
    write(R/'inputs/completion.json',dict(state='complete',datasets=len(report),files=len(files),exact_stairway_L_and_histogram_parity=True))
    return read(R/'inputs/completion.json')
