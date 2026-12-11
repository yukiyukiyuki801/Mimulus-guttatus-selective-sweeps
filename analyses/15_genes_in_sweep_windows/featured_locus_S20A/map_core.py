"""Original-called core-allele frequencies in the frozen 55 merged populations."""
from pathlib import Path
import csv,json,collections,sys,math
import numpy as np
from cyvcf2 import VCF
R=Path(__file__).resolve().parents[1];B=R.parents[1]
H=B/'selection_scans/climate_candidate_haplotype_tables_20261111'
def rows(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def table(p,rr):
    with p.open('w') as f:w=csv.DictWriter(f,fieldnames=list(rr[0]),delimiter='\t');w.writeheader();w.writerows(rr)
def run(gene):
    cases=json.loads((H/'design/cases.json').read_text());q=next(x for x in cases if x['gene_id']==gene);case=H/'cases'/f'{q["id"]:03d}_{gene}'
    j=json.loads((case/'completion.json').read_text());core=j.get('core');out=R/'inputs'/gene;out.mkdir(exist_ok=True,parents=True)
    if not core:
        (out/'map_status.json').write_text(json.dumps(dict(state='not_estimable',reason=j.get('reason','No core allele'))));return
    p=B/'smcpp_runs/smcpp_final/vcf/hutchinson_unfiltered.vcf.gz';v=VCF(str(p));sid={s:i for i,s in enumerate(v.samples)}
    members=rows(R/'inputs/map_sample_populations.tsv');popmeta=rows(R/'inputs/merged_population_metadata.tsv');assert len(members)==559 and len({x['population'] for x in members})==55 and all(x['sample'] in sid for x in members)
    found=[]
    for rec in v(f'{core["chrom"]}:{core["position1"]}-{core["position1"]}'):
        if rec.POS==core['position1'] and rec.REF==core['REF'] and rec.ALT==[core['ALT']]:found.append(rec)
    if len(found)!=1:raise ValueError(('Core reference/ALT missing or duplicate',core,len(found)))
    z=found[0];gt=np.array(z.genotypes,dtype=int)[:,:2];dp=z.format('DP');assert dp is not None
    depth=np.asarray(dp).reshape(len(v.samples),-1)[:,0];valid=(gt>=0).all(1)&(gt<=1).all(1)&(depth>=3)
    if z.QUAL is None or z.QUAL<30:valid[:]=False
    alleleindex=0 if core['enriched_base']==z.REF else 1;assert core['enriched_base'] in [z.REF,z.ALT[0]]
    sample=[];by=collections.defaultdict(list)
    for x in members:
        i=sid[x['sample']];n=int((gt[i]==alleleindex).sum()) if valid[i] else ''
        rr=dict(gene_id=gene,chrom=core['chrom'],position1=core['position1'],reference=core['REF'],alternate=core['ALT'],mapped_base=core['enriched_base'],sample=x['sample'],population=x['population'],complete_called=bool(valid[i]),depth=int(depth[i]),allele_count=n,called_chromosomes=2 if valid[i] else 0);sample.append(rr);by[x['population']].append(rr)
    sums=[]
    for m in popmeta:
        pp=by[m['population']];n=sum(x['called_chromosomes'] for x in pp);k=sum(int(x['allele_count']) for x in pp if x['complete_called']);sums.append(dict(m,gene_id=gene,mapped_base=core['enriched_base'],core_position1=core['position1'],allele_copies=k,called_chromosomes=n,frequency=k/n if n else '',missing_diploids=sum(not x['complete_called'] for x in pp),low_call_fraction_flag=n<.8*2*len(pp)))
    table(out/'map_populations.tsv',sums);table(out/'map_original_genotypes.tsv',sample)
    (out/'core.json').write_text(json.dumps(core,indent=2)+'\n');(out/'map_status.json').write_text(json.dumps(dict(state='complete',populations=55,samples=559,called_diploids=sum(x['complete_called'] for x in sample),source_vcf=str(p),mu_not_used=True,called_only=True,DP_min=3,QUAL_min=30,missing_never_imputed=True),indent=2)+'\n');v.close()
    print(gene,'map',len(sums),'populations',sum(x['complete_called'] for x in sample),'called diploids')
if __name__=='__main__':run(sys.argv[1])
