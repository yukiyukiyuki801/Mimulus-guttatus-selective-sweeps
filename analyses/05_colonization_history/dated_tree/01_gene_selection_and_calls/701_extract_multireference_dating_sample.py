#!/usr/bin/env python3
"""Export corresponding fourfold bases; missing calls stay N, phase is never guessed."""
import argparse
import json
from collections import Counter
from pathlib import Path
from statistics import median
import pysam

ROOT=Path('phylogeny_dating/recent_guttatus_coalescent_20261023/multireference').resolve()
IUPAC={frozenset('AG'):'R',frozenset('CT'):'Y',frozenset('CG'):'S',frozenset('AT'):'W',frozenset('GT'):'K',frozenset('AC'):'M'}
COMPLEMENT=str.maketrans('ACGTRYSWKMN','TGCAYRSWMKN')

def main():
    p=argparse.ArgumentParser();p.add_argument('--task',type=int,required=True)
    p.add_argument('--manifest',type=Path);args=p.parse_args()
    task=next(t for t in json.loads((args.manifest or (ROOT/'design/mapping_tasks.json')).read_text()) if t['task_id']==args.task)
    sid=task['sequence_id'];taxon=task['mapping_reference_id'];folder=ROOT/'calls'/sid
    loci=json.loads((ROOT/'design/cross_reference_loci.json').read_text())['loci']
    required={(l['references'][taxon]['chrom'],pos) for l in loci for pos in l['references'][taxon]['fourfold_positions_transcript_order_1based']}
    calls={};masked=set();positive=[]
    with pysam.VariantFile(folder/'all_sites.bcf') as f:
        assert list(f.header.samples)==[sid],list(f.header.samples)
        for r in f:
            if any(len(a)!=1 for a in r.alleles):
                for pos in range(max(1,r.pos-5),r.stop+6):
                    if (r.chrom,pos) in required:masked.add((r.chrom,pos))
                continue
            key=(r.chrom,r.pos)
            if key not in required:continue
            s=r.samples[sid];dp=s.get('DP') or 0
            if dp>0:positive.append(dp)
            calls[key]=dict(alleles=list(r.alleles),GT=s.get('GT'),DP=dp,GQ=s.get('GQ'),QUAL=r.qual,AD=s.get('AD'))
    cap=2.5*median(positive) if positive else 0
    phased={}
    with pysam.VariantFile(folder/'read_phased.vcf.gz') as f:
        for r in f:
            if (r.chrom,r.pos) not in required:continue
            s=r.samples[sid];phased[(r.chrom,r.pos)]=dict(alleles=list(r.alleles),GT=s.get('GT'),PS=s.get('PS'),phased=s.phased)
    result=[];qc=Counter()
    for locus in loci:
        rr=locus['references'][taxon];symbols=[];haps=[];het=[]
        for pos in rr['fourfold_positions_transcript_order_1based']:
            key=(rr['chrom'],pos);r=calls.get(key);base='N';pair=('N','N')
            reason='missing'
            if r and key not in masked:
                gt=r['GT'];confidence=r['GQ']
                # REF-only records lack GQ: use reference-site caller QUAL.
                if confidence is None and gt==(0,0) and len(r['alleles'])==1:confidence=r['QUAL']
                valid=gt is not None and len(gt)==2 and None not in gt and r['DP']>=5 and r['DP']<=cap and confidence is not None and confidence>=20
                if valid:
                    pair=tuple(r['alleles'][i] for i in gt)
                    valid=all(len(a)==1 and a in 'ACGT' for a in pair)
                    if valid and pair[0]!=pair[1]:
                        ad=r['AD'];valid=ad is not None and all(ad[i] is not None and ad[i]>=2 for i in gt)
                if valid:
                    base=pair[0] if pair[0]==pair[1] else IUPAC[frozenset(pair)]
                    reason='callable'
                    if pair[0]!=pair[1]:het.append((len(symbols),key))
                else:pair=('N','N');reason='filtered'
            elif key in masked:reason='indel_neighborhood'
            qc[reason]+=1;symbols.append(base);haps.append(pair)
        phase_ok=True
        if len(het)>1:
            records=[phased.get(key) for _,key in het]
            phase_ok=all(r and r['phased'] and r['PS'] is not None for r in records) and len({r['PS'] for r in records if r})==1
        if phase_ok:
            for index,key in het:
                r=phased.get(key)
                if r and r['phased'] and r['GT'] is not None and None not in r['GT']:
                    phased_pair=tuple(r['alleles'][i] for i in r['GT'])
                    assert sorted(phased_pair)==sorted(haps[index]),(sid,key)
                    haps[index]=phased_pair
        def orient(s):return s.translate(COMPLEMENT) if rr['strand']=='-' else s
        seq=orient(''.join(symbols))
        hs=[orient(''.join(pair[i] for pair in haps)) for i in (0,1)] if phase_ok else None
        result.append(dict(locus_id=locus['locus_id'],diploid_IUPAC=seq,callable_fraction=sum(b!='N' for b in seq)/len(seq),
                           haplotypes=hs,read_phase_resolved=phase_ok,heterozygous_sites=len(het)))
    payload=dict(sequence_id=sid,sample_id=task['sample_id'],reference_id=taxon,loci=result,
                 QC=dict(qc),maximum_depth=cap,reference_fill_for_missing_calls=False,
                 input_mode=task.get('input_mode','remapped_original_reads'),
                 full_panel_ready=False,calibrated_inference_ready=False)
    (folder/'ortholog_sequences.json').write_text(json.dumps(payload,indent=2)+'\n')
    print(json.dumps(dict(sample=sid,loci=len(result),QC=dict(qc)),indent=2))

if __name__=='__main__':main()
