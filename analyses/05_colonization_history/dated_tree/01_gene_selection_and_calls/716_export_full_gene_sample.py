#!/usr/bin/env python3
"""Export coverage-masked full CDS; never fill unobserved sites with reference."""
import bisect,csv,gzip,heapq,json,sys
from collections import defaultdict,Counter
from pathlib import Path
import pysam
ROOT=Path('phylogeny_dating/recent_guttatus_coalescent_20261023/all_genes_full_CDS').resolve()
MULTI=ROOT.parent/'multireference'
IUPAC={frozenset(k):v for k,v in [('AC','M'),('AG','R'),('AT','W'),('CG','S'),('CT','Y'),('GT','K')]}
COMP=str.maketrans('ACGTMRYKSWN','TGCAKYRM SWN'.replace(' ',''))
def main():
    rows=list(csv.DictReader((ROOT/'design/samples.tsv').open(),delimiter='\t'))
    row=rows[int(sys.argv[1])-1];sid=row['sequence_id']
    panel=json.loads((ROOT/'design/full_gene_panel.json').read_text())['loci']
    sequences=[bytearray(b'N'*g['length']) for g in panel]
    regions=defaultdict(list)
    for i,g in enumerate(panel):
        for e in g['exons']:regions[e['chrom']].append((e['start_1based'],e['end_1based'],i,e['CDS_offset'],e['strand']))
    for chrom in regions:regions[chrom].sort()
    cap=json.loads((MULTI/'calls'/sid/'ortholog_sequences.json').read_text())['maximum_depth']
    # An interval index supports overlapping genes and masking indel flanks already visited.
    starts={c:[e[0] for e in xx] for c,xx in regions.items()}
    prefix={}
    for c,xx in regions.items():
        vv=[];m=0
        for e in xx:m=max(m,e[1]);vv.append(m)
        prefix[c]=vv
    def overlaps(c,lo,hi):
        a=bisect.bisect_left(prefix[c],lo);b=bisect.bisect_right(starts[c],hi)
        return [e for e in regions[c][a:b] if e[1]>=lo]
    def write(e,pos,base):
        s,t,i,o,st=e
        offset=o+(pos-s if st=='+' else t-pos)
        sequences[i][offset]=ord(base if st=='+' else base.translate(COMP))
    counts=Counter();chrom=None;cursor=0;active=[];masked_until=0
    for rec in pysam.VariantFile(str(ROOT/'calls'/sid/'all_sites.bcf')):
        c,p=rec.contig,rec.pos
        if c not in regions:continue
        if c!=chrom:chrom=c;cursor=0;active=[];masked_until=0
        xx=regions[c]
        while cursor<len(xx) and xx[cursor][0]<=p:
            e=xx[cursor];heapq.heappush(active,(e[1],cursor,e));cursor+=1
        while active and active[0][0]<p:heapq.heappop(active)
        if any(len(a)!=1 or a not in 'ACGT' for a in rec.alleles):
            lo=max(1,p-5);hi=p+len(rec.ref)-1+5;masked_until=max(masked_until,hi)
            for e in overlaps(c,lo,hi):
                for q in range(max(e[0],lo),min(e[1],hi)+1):write(e,q,'N')
            counts['indel_records']+=1;continue
        if p<=masked_until:continue
        sample=next(iter(rec.samples.values()));gt=sample.get('GT');dp=sample.get('DP') or 0
        confidence=sample.get('GQ')
        if confidence is None:confidence=rec.qual or 0
        if not gt or None in gt or dp<5 or dp>cap or confidence<20:continue
        aa=[rec.alleles[j] for j in gt]
        if len(set(aa))>1:
            ad=sample.get('AD')
            if not ad or any(ad[j] is None or ad[j]<2 for j in set(gt)):continue
            base=IUPAC.get(frozenset(aa),'N')
        else:base=aa[0]
        for _,_,e in active:write(e,p,base)
        counts['usable_genomic_sites']+=1
    target=ROOT/'sequences'/f'{sid}.fa.gz';tmp=target.with_suffix('.tmp')
    with gzip.open(tmp,'wt') as out:
        for gene,seq in zip(panel,sequences):out.write('>'+gene['locus_id']+'\n'+seq.decode()+'\n')
    tmp.replace(target)
    (ROOT/'sequences'/f'{sid}.qc.json').write_text(json.dumps(dict(sequence_id=sid,maximum_depth=cap,genes=len(panel),counts=dict(counts)),indent=2)+'\n')
    print(sid,len(panel),dict(counts))
if __name__=='__main__':main()
