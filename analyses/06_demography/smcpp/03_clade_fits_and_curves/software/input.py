"""Representative genotypes on the frozen accepted parental fourfold panel."""
from common import *
import collections,gzip,math,importlib.util
import numpy as np
OLD=B/'smcpp_runs/smcpp_hierarchical_literature_20261115'
OBS=B/'smcpp_runs/smcpp_hierarchical_observed_20261115'
spec=importlib.util.spec_from_file_location('verified_parent_encoder',OLD/'software/input.py')
P=importlib.util.module_from_spec(spec);spec.loader.exec_module(P)
AFFECTED={'north_clade','coast_clade','south_clade','guttatus_species'}

def subset_observations(d,parent,cache,orders):
    # Apply the original accepted-parent mask once, before subsampling; this
    # reproduces the old subset-only approach without re-ascertaining sites.
    pos,pan,pac,_=P.observed(parent,cache,orders)
    assert {x['source'] for x in d['samples']}=={'hutchinson'}
    raw=cache['hutchinson'];ix=np.searchsorted(raw['pos'],pos)
    assert np.array_equal(raw['pos'][ix],pos)
    col=[orders['hutchinson'][x['sample']] for x in d['samples']]
    g=raw['dosage'][np.ix_(ix,col)]
    an=2*(g>=0).sum(1,dtype=np.int32);ac=np.maximum(g,0).sum(1,dtype=np.int32)
    # Independently add each selected diploid to verify vectorized AN/AC.
    ca=np.zeros(len(pos),np.int32);cb=ca.copy()
    for j in range(g.shape[1]):ca+=2*(g[:,j]>=0);cb+=np.where(g[:,j]>=0,g[:,j],0)
    assert np.array_equal(an,ca) and np.array_equal(ac,cb)
    by={x['sample']:j for j,x in enumerate(d['samples'])}
    di=np.array([g[:,by[x['sample']]] for x in d['distinguished']],dtype=np.int16)
    return pos,an,ac,di,pan,pac

def encode(chrom):
    ds=[x for x in read(R/'design/datasets.json') if x['id'] in AFFECTED]
    parents={x['id']:x for x in read(R/'design/parent_datasets.json')}
    source=read(R/'design/sources.json')['hutchinson'];orders={'hutchinson':{s:i for i,s in enumerate(source['selected'])}}
    outputs={};audits=[];hashers={};coverage={}
    for d in ds:
        hashers[d['id']]=hashlib.sha256()
        for j in range(len(d['distinguished'])):
            dest=R/f'inputs/{d["id"]}/{chrom["chrom"]}.di{j+1}.smc.gz';dest.parent.mkdir(parents=True,exist_ok=True)
            fh=gzip.open(str(dest)+'.partial','wt',compresslevel=3)
            fh.write('# SMC++ '+json.dumps(P.smc_header(d,j))+'\n');outputs[d['id'],j]=(dest,fh);coverage[d['id'],j]=0
    try:
        for bi in range(math.ceil(chrom['length']/1e6)):
            with np.load(STAIRWAY/f'inputs/hutchinson/{chrom["chrom"]}/block_{bi:03d}.npz') as z:cache={'hutchinson':{k:z[k] for k in z.files}}
            with np.load(STAIRWAY/f'inputs/hist/{chrom["chrom"]}_{bi:03d}.npz') as hist:
                for d in ds:
                    parent=parents[d['id']];pos,an,ac,di,pan,pac=subset_observations(d,parent,cache,orders)
                    h=hist[d['id']+'_hist'];h=h[h[:,0]>=parent['stairway_nseq']]
                    assert len(pos)==int(h[:,2].sum())
                    assert collections.Counter(zip(pan.tolist(),pac.tolist()))=={(int(a),int(b)):int(n) for a,b,n in h}
                    hashers[d['id']].update(pos.astype('<i4').tobytes())
                    observed=an>0;variable=(ac>0)&(ac<an);L=int(observed.sum());S=int(variable.sum())
                    assert np.all((0<=ac)&(ac<=an)) and np.all(an<=2*d['n_individuals'])
                    audits.append(dict(dataset=d['id'],chrom=chrom['chrom'],block=bi,parent_L=len(pos),L=L,variable=S,monomorphic=L-S,subset_unobserved=int((~observed).sum()),parent_AN_AC_parity=True,subset_independent_AN_AC_parity=True))
                    lo=bi*1000000;hi=min(chrom['length'],lo+1000000)
                    for j,a0 in enumerate(di):
                        a=a0.copy();known=a>=0;n=an-2*known;b=ac-np.maximum(a,0)
                        fixed=(a==2)&(b==n);a[fixed]=0;b[fixed]=0
                        assert np.all((b>=0)&(b<=n)&(n<=2*(d['n_individuals']-1)))
                        rows=P.encode_rows(pos,a,b,n,lo,hi);np.savetxt(outputs[d['id'],j][1],rows,fmt='%d',delimiter=' ');coverage[d['id'],j]+=int(known.sum())
            write(R/f'work/{chrom["chrom"]}.progress.json',dict(block=bi+1,blocks=math.ceil(chrom['length']/1e6),samples={d['id']:d['n_individuals'] for d in ds}))
    finally:
        for dest,fh in outputs.values():fh.close()
    parent_hashes=read(OBS/f'results/input_audits/{chrom["chrom"]}.json')['site_position_hashes']
    hashes={k:v.hexdigest() for k,v in hashers.items()}
    assert all(hashes[k]==parent_hashes[k] for k in hashes)
    files=[]
    for (name,j),(dest,_) in outputs.items():
        Path(str(dest)+'.partial').replace(dest)
        files.append(dict(dataset=name,chrom=chrom['chrom'],distinguished_index=j+1,path=str(dest),sha256=sha(dest),physical_span=chrom['length'],distinguished_called_sites=coverage[name,j]))
    tsv(R/f'results/input_audits/{chrom["chrom"]}.tsv',audits)
    write(R/f'results/input_audits/{chrom["chrom"]}.json',dict(files=files,site_position_hashes=hashes,parent_coordinate_hashes_match=True,independent_subset_genotype_count_parity=True))
    return dict(state='complete',chrom=chrom['chrom'],files=len(files),parent_coordinate_parity=True,subset_genotype_parity=True)

def assemble():
    ds=read(R/'design/datasets.json');cs=read(R/'design/chromosomes.json');files=[];blocks=[]
    for c in cs:
        q=read(R/f'results/input_audits/{c["chrom"]}.json');assert q['parent_coordinate_hashes_match'] and q['independent_subset_genotype_count_parity'];files+=q['files'];blocks+=table(R/f'results/input_audits/{c["chrom"]}.tsv')
    summary=[]
    for d in ds:
        name=d['id']
        if name not in AFFECTED:
            files += [x for x in table(OLD/'results/input_files.tsv') if x['dataset']==name]
            q=next(x for x in table(OLD/'results/input_summary.tsv') if x['dataset']==name);q=dict(q,sampling='unchanged completed dataset');summary.append(q);continue
        a=[x for x in blocks if x['dataset']==name];parentL=sum(int(x['parent_L']) for x in a);L=sum(int(x['L']) for x in a);S=sum(int(x['variable']) for x in a)
        assert parentL==d['parent_fourfold_L'] and 0<L<=parentL
        assert len([f for f in files if f['dataset']==name])==14*len(d['distinguished'])
        summary.append(dict(dataset=name,n_individuals=d['n_individuals'],L=L,variable=S,monomorphic=L-S,variable_fraction=S/L,parent_fourfold_L=parentL,subset_unobserved=parentL-L,parent_coordinate_parity=True,subset_genotype_parity=True,n_distinguished=len(d['distinguished']),files=14*len(d['distinguished']),sampling='saved topology_split seed20260617'))
    assert len(summary)==18
    for d in ds:assert len([f for f in files if f['dataset']==d['id']])==14*len(d['distinguished'])
    tsv(R/'results/input_summary.tsv',summary);tsv(R/'results/input_files.tsv',files)
    write(R/'inputs/completion.json',dict(state='complete',datasets=18,new_subsampled_datasets=4,reused_completed_datasets=14,files=len(files),parent_coordinate_parity=True,independent_subset_genotype_count_parity=True,unobserved_positions_never_invariant=True))
    return read(R/'inputs/completion.json')
