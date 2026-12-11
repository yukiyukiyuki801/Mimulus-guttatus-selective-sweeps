#!/usr/bin/env python3
"""Prepare complete coding sequences for every reference-defined single-copy group."""
import csv,gzip,json
from collections import defaultdict,Counter
from pathlib import Path
from urllib.parse import unquote
from Bio import SeqIO
from Bio.Seq import Seq

BASE=Path('phylogeny_dating/recent_guttatus_coalescent_20261023').resolve()
REFS=BASE/'multireference';OLD=Path('phylogeny_dating/ortholog_calibrated_20261023').resolve()
ROOT=BASE/'all_genes_full_CDS'

def main():
    for sub in ['design','calls','sequences','alignments','logs','software']:(ROOT/sub).mkdir(parents=True,exist_ok=True)
    taxon='Mimulus_guttatus_IM62'
    manifest=json.loads((REFS/'design/reference_manifest.json').read_text());ref=next(r for r in manifest if r['reference_id']==taxon)
    result=Path(json.loads((REFS/'ortholog_catalogue/catalogue_summary.json').read_text())['orthofinder_result'])
    single=set((result/'Orthogroups/Orthogroups_SingleCopyOrthologues.txt').read_text().split())
    rows=[r for r in csv.DictReader((result/'Orthogroups/Orthogroups.tsv').open(),delimiter='\t') if r['Orthogroup'] in single]
    genes={r['normalized_id']:r for r in csv.DictReader((OLD/'design/normalized_gene_map.tsv').open(),delimiter='\t') if r['taxon_id']==taxon}
    genome={r.id:str(r.seq).upper() for r in SeqIO.parse(ref['genome'],'fasta')}
    cds={r.id:str(r.seq).upper() for r in SeqIO.parse(REFS/'cds'/(taxon+'.cds.fa'),'fasta')}
    exons=defaultdict(list);aliases={}
    with gzip.open(ref['gff'],'rt') as f:
        for line in f:
            if line.startswith('##FASTA'):break
            if line.startswith('#') or not line.strip():continue
            c=line.rstrip().split('\t');a={k:unquote(v) for k,v in (x.split('=',1) for x in c[8].rstrip(';').split(';') if '=' in x)}
            if c[2]=='mRNA' and 'Name' in a:aliases[a['Name']]=a['ID']
            if c[2]=='CDS':
                for key in a.get('Parent','').split(','):
                    if key:exons[key].append([c[0],int(c[3]),int(c[4]),c[6]])
    loci=[];rejected=Counter();bed=[]
    for row in sorted(rows,key=lambda r:r['Orthogroup']):
        key=row[taxon].strip();assert key and ',' not in key
        meta=genes[key];xx=exons.get(aliases.get(meta['cds_id'],meta['cds_id']),[])
        if not xx or len({x[0] for x in xx})!=1 or len({x[3] for x in xx})!=1 or any(x[0] not in genome or not x[0].startswith('Chr_') for x in xx):
            rejected['no_unique_main_genome_coding_coordinates']+=1;continue
        xx=sorted([x[:] for x in xx],key=lambda x:x[1],reverse=xx[0][3]=='-')
        seq=''.join(genome[c][s-1:e] if st=='+' else str(Seq(genome[c][s-1:e]).reverse_complement()) for c,s,e,st in xx)
        if seq.endswith(('TAA','TGA','TAG')):
            seq=seq[:-3];remaining=3
            while remaining:
                c,s,e,st=xx[-1];n=min(remaining,e-s+1);remaining-=n
                if n==e-s+1:xx.pop()
                elif st=='+':xx[-1][2]-=n
                else:xx[-1][1]+=n
        if seq!=cds[key] or len(seq)%3:
            rejected['CDS_genome_annotation_mismatch']+=1;continue
        offset=0;coded=[]
        for c,s,e,st in xx:
            coded.append(dict(chrom=c,start_1based=s,end_1based=e,strand=st,CDS_offset=offset));offset+=e-s+1;bed.append((c,s-1,e))
        assert offset==len(seq)
        loci.append(dict(locus_id=row['Orthogroup'],reference_gene=meta['gene_id'],reference_transcript=meta['cds_id'],reference_CDS=seq,length=len(seq),strand=xx[0][3],chrom=xx[0][0],exons=coded,orthogroup_genes={k:v for k,v in row.items() if k!='Orthogroup'}))
    assert len(loci)>10000,(len(loci),rejected)
    merged=[]
    for c,s,e in sorted(set(bed)):
        if merged and merged[-1][0]==c and s<=merged[-1][2]:merged[-1]=(c,merged[-1][1],max(merged[-1][2],e))
        else:merged.append((c,s,e))
    (ROOT/'design/full_gene_regions.bed').write_text(''.join(f'{c}\t{s}\t{e}\n' for c,s,e in merged))
    payload=dict(loci=loci,strict_single_copy_orthogroups=len(single),coordinate_validated_genes=len(loci),rejections=dict(rejected),all_coding_positions=True,fourfold_filter=False,gene_count_cap=None,reference=ref['genome'],merged_target_bases=sum(e-s for c,s,e in merged))
    (ROOT/'design/full_gene_panel.json').write_text(json.dumps(payload)+'\n')
    settings=dict(mutation_rate_per_site_per_generation=1.5e-8,generation_time_years=1,all_genes_passing_filters=True,
        gene_occupancy='At least one usable individual sequence in each of five species after alignment/trimming',species=['guttatus','NAS','TILI','MINOR','CAESPITOSA'],
        maximum_missing_per_retained_individual_gene=.2,minimum_trimmed_gene_length_bp=150,alignment='MAFFT protein alignment with coding back-translation',trimming='trimAl automated1 on protein columns; retain corresponding nucleotide codons',
        minimum_mapping_quality=30,minimum_base_quality=20,minimum_depth=5,minimum_confidence=20,heterozygous_minimum_allele_reads=2,
        high_depth_filter='2.5 times the sample median target depth from completed IM62 sequence QC',mutation_or_variability_filter=False,
        soft_node_calibrations=True,dating_sites='Full coding DNA; no fourfold restriction',not_a_500_window_analysis=True)
    (ROOT/'design/settings.json').write_text(json.dumps(settings,indent=2)+'\n')
    (ROOT/'design/samples.tsv').write_text((REFS/'design/sample_reference_assignments.tsv').read_text())
    print(json.dumps({k:v for k,v in payload.items() if k!='loci'},indent=2))

if __name__=='__main__':main()
