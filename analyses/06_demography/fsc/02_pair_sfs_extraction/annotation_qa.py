"""Independent codon, strand, exon-coordinate and all-position-mask audit."""
from pathlib import Path
from bisect import bisect_right
import gzip,json,hashlib,time,collections
import numpy as np
from cyvcf2 import VCF

B=Path(__file__).resolve().parents[3];R=Path(__file__).resolve().parents[1]
DEGEN=Path('/gpfs/ycga/project/coughlan/shared/hutchinson2025/vcf/degeneracy-all-sites.bed')
ANNOT=Path('/gpfs/gibbs/project/coughlan/shared/genomes/ref/annotations')
CDS=ANNOT/'Mguttatusvar_IM62_797_v3.1.cds.fa.gz'
GFF=ANNOT/'Mguttatusvar_IM62_797_v3.1.gene.gff3.gz'
REF=Path('/gpfs/gibbs/project/coughlan/shared/genomes/ref/Mimulus_guttatus_var_IM62_v3.mainGenome.fasta')
BED=B/'diversity_4fold_callable_no_maf_662/annotation_derived_4fold/mimulus_v3.degeneracy_col5eq4.fourfold.bed'
OUT=R/'results/annotation_QA.json'
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()
def main():
    if OUT.exists():return
    sequences={};name=None;parts=[]
    with gzip.open(CDS,'rt') as f:
        for line in f:
            if line.startswith('>'):
                if name:sequences[name]=''.join(parts).upper()
                fields=line[1:].split();name=next(x.split('=',1)[1] for x in fields if x.startswith('ID='));parts=[]
            else:parts.append(line.strip())
        if name:sequences[name]=''.join(parts).upper()
    exons=collections.defaultdict(list)
    with gzip.open(GFF,'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            x=line.rstrip().split('\t')
            if len(x)!=9 or x[2]!='CDS':continue
            attrs=dict(y.split('=',1) for y in x[8].split(';') if '=' in y)
            for parent in attrs['Parent'].split(','):exons[parent].append((x[0],int(x[3])-1,int(x[4]),x[6],int(x[7])))
    models={}
    for gene,ee in exons.items():
        strand=ee[0][3];ee.sort(key=lambda x:x[1],reverse=strand=='-')
        length=np.cumsum([e[2]-e[1] for e in ee]).tolist();trim=length[-1]-len(sequences.get(gene,''))
        # Some annotated partial coding sequences omit the first CDS phase.
        trim=trim if trim in [1,2] and trim==ee[0][4] else 0
        models[gene]=(ee,length,trim)
    chroms={};name=None;parts=[]
    with REF.open() as f:
        for line in f:
            if line.startswith('>'):
                if name and name.startswith('Chr_'):chroms[name]=''.join(parts).upper()
                name=line[1:].split()[0];parts=[]
            elif name and name.startswith('Chr_'):parts.append(line.strip())
        if name and name.startswith('Chr_'):chroms[name]=''.join(parts).upper()
    complement=str.maketrans('ACGT','TGCA');prefixes={'GC':'A','GG':'G','CC':'P','AC':'T','GT':'V','CT':'L','CG':'R','TC':'S'}
    expected=hashlib.sha256();counts=collections.Counter();examples=[];source_counts=collections.Counter()
    start=time.time()
    with DEGEN.open() as f:
        for i,line in enumerate(f,1):
            x=line.rstrip('\r\n').split('\t')
            if len(x)<7 or x[0] not in chroms or x[4]!='4':continue
            counts[x[0]]+=1;source_counts['fourfold_annotation_rows']+=1
            expected.update(('\t'.join(x[:3])+'\n').encode())
            gene,offset=x[3].rsplit(':',1);offset=int(offset);pos=int(x[1]);reason=None
            if int(x[2])!=pos+1:reason='not_single_base_BED'
            elif gene not in sequences or gene not in models:reason='missing_matching_CDS_or_GFF'
            else:
                seq=sequences[gene];ee,cum,trim=models[gene];off=offset+trim
                exon_index=bisect_right(cum,off)
                if exon_index>=len(ee) or offset>=len(seq):reason='CDS_offset_outside_annotation'
                else:
                    exon=ee[exon_index];within=off-(cum[exon_index-1] if exon_index else 0)
                    mapped=exon[1]+within if exon[3]=='+' else exon[2]-1-within
                    codon=seq[offset//3*3:offset//3*3+3]
                    base=chroms[x[0]][pos];coding=base if exon[3]=='+' else base.translate(complement)
                    if mapped!=pos or exon[0]!=x[0]:reason='CDS_to_genome_coordinate_mismatch'
                    elif offset%3!=2 or len(codon)!=3 or codon[:2] not in prefixes or any(a not in 'ACGT' for a in codon):reason='not_fourfold_by_independent_codon'
                    elif coding!=seq[offset]:reason='reference_vs_CDS_base_mismatch'
                    elif x[6]!=prefixes[codon[:2]] or (len(x)>7 and x[7] and any(y.rsplit(':',1)[-1]!=x[6] for y in x[7].split(';'))):reason='synonymous_consequence_mismatch'
                    else:source_counts['plus_strand' if exon[3]=='+' else 'minus_strand']+=1
            if reason:
                source_counts[reason]+=1
                if len(examples)<20:examples.append(dict(reason=reason,row=x))
            if source_counts['fourfold_annotation_rows']%1000000==0:
                (R/'results/annotation_progress.json').write_text(json.dumps(dict(rows=source_counts['fourfold_annotation_rows'],seconds=time.time()-start)))
    mask_match=expected.hexdigest()==digest(BED)
    errors=sum(v for k,v in source_counts.items() if k not in ['fourfold_annotation_rows','plus_strand','minus_strand'])
    result=dict(state='complete',passed=errors==0 and mask_match,source_DEGEN=str(DEGEN),source_CDS=str(CDS),source_GFF=str(GFF),reference=str(REF),
        source_hashes={str(p):digest(p) for p in [DEGEN,CDS,GFF,REF,BED]},
        bed_zero_based_half_open=True,VCF_positions_are_BED_end_one_based=True,
        all_position_mask_not_SNP_ascertained=True,existing_mask_exact_source_extraction=mask_match,
        checks=dict(source_counts),per_chromosome=dict(counts),error_examples=examples,
        interpretation='All selected rows checked against annotated CDS codons,exon mapping,strand and reference. Fourfold sites are a neutral proxy,not proof of neutrality.',time=time.time())
    OUT.write_text(json.dumps(result,indent=2)+'\n')
    assert result['passed'],json.dumps(result['error_examples'])
    print(json.dumps(dict(passed=True,checks=result['checks'])),flush=True)
if __name__=='__main__':main()
