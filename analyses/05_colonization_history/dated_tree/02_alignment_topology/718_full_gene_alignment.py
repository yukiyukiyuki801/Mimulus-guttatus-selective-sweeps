#!/usr/bin/env python3
"""Transpose full-CDS exports, align proteins, trim, backtranslate, assemble all passing loci."""
import csv,gzip,json,re,subprocess,sys
from collections import Counter
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
ROOT=Path('phylogeny_dating/recent_guttatus_coalescent_20261023/all_genes_full_CDS').resolve()
def samples():return list(csv.DictReader((ROOT/'design/samples.tsv').open(),delimiter='\t'))
def panel():return json.loads((ROOT/'design/full_gene_panel.json').read_text())['loci']
def transpose():
    genes=panel();rows=samples();allseq={}
    for row in rows:
        with gzip.open(ROOT/'sequences'/(row['sequence_id']+'.fa.gz'),'rt') as f:allseq[row['sequence_id']]={r.id:str(r.seq) for r in SeqIO.parse(f,'fasta')}
        assert len(allseq[row['sequence_id']])==len(genes)
    dest=ROOT/'unaligned';dest.mkdir(exist_ok=True)
    for g in genes:
        with (dest/(g['locus_id']+'.fa')).open('w') as f:
            for row in rows:
                sid=row['sequence_id'];seq=allseq[sid][g['locus_id']]
                if 1-seq.count('N')/len(seq)>=.8:f.write('>'+sid+'\n'+seq+'\n')
    print('Transposed',len(genes),'genes',len(rows),'samples')
def align(batch):
    genes=panel();rows=samples();species={r['sequence_id']:r['species_label'] for r in rows};expected=set(species.values())
    trimal=ROOT/'software/trimal_source/source/trimal';summary=[]
    for g in genes[(batch-1)*100:batch*100]:
        gid=g['locus_id'];work=ROOT/'alignments'/gid;work.mkdir(exist_ok=True)
        qc=work/'qc.json'
        if qc.exists():summary.append(json.loads(qc.read_text()));continue
        seqs={r.id:str(r.seq) for r in SeqIO.parse(ROOT/'unaligned'/(gid+'.fa'),'fasta')}
        result=dict(gene=gid,input_individuals=len(seqs),input_bp=g['length'],retained=False)
        if {species[s] for s in seqs}!=expected:result['reason']='species_absent_before_alignment'
        else:
            cleaned={};proteins={};stops=0
            for sid,seq in seqs.items():
                codons=[seq[j:j+3] for j in range(0,len(seq),3)];aa=list(str(Seq(seq).translate()))
                for j,a in enumerate(aa):
                    if a=='*':aa[j]='X';codons[j]='NNN';stops+=1
                cleaned[sid]=codons;proteins[sid]=''.join(aa)
            protein=work/'protein.fa';protein.write_text(''.join('>'+s+'\n'+a+'\n' for s,a in proteins.items()))
            with (work/'protein_aligned.fa').open('w') as out,(work/'mafft.log').open('w') as err:
                subprocess.run(['mafft','--auto','--thread','2',str(protein)],stdout=out,stderr=err,check=True)
            aligned={r.id:str(r.seq) for r in SeqIO.parse(work/'protein_aligned.fa','fasta')}
            # Unknown amino acids are missing for column trimming, but their DNA ambiguity is retained.
            masked=work/'protein_aligned_missing.fa';masked.write_text(''.join('>'+s+'\n'+a.replace('X','-')+'\n' for s,a in aligned.items()))
            proc=subprocess.run([str(trimal),'-in',str(masked),'-out',str(work/'protein_trimmed.fa'),'-automated1','-colnumbering'],capture_output=True,text=True,check=True)
            (work/'trimal.log').write_text(proc.stdout+'\n'+proc.stderr)
            line=next((x for x in proc.stdout.splitlines() if '#ColumnsMap' in x),None)
            if line is None:raise RuntimeError('trimAl did not report column map: '+proc.stdout+proc.stderr)
            columns=[int(x.strip()) for x in line.split('\t')[-1].split(',') if x.strip()]
            back={}
            for sid,aa in aligned.items():
                cursor=0;codons=[]
                for a in aa:
                    if a=='-':codons.append('NNN')
                    else:codons.append(cleaned[sid][cursor]);cursor+=1
                assert cursor==len(cleaned[sid])
                dna=''.join(codons[k] for k in columns)
                if dna and dna.count('N')/len(dna)<=.2:back[sid]=dna
            result.update(trimmed_bp=len(columns)*3,usable_individuals=len(back),masked_stop_codons=stops,present_species=sorted({species[s] for s in back}))
            if len(columns)*3<150:result['reason']='trimmed_length_below_150bp'
            elif {species[s] for s in back}!=expected:result['reason']='species_absent_after_trimming'
            else:
                result['retained']=True
                (work/'coding_trimmed.fa').write_text(''.join('>'+s+'\n'+a+'\n' for s,a in back.items()))
        qc.write_text(json.dumps(result,indent=2)+'\n');summary.append(result)
    print(json.dumps(dict(batch=batch,processed=len(summary),retained=sum(r['retained'] for r in summary))))
def assemble():
    genes=panel();rows=samples();out={r['sequence_id']:[] for r in rows};stats=[];offset=0
    with (ROOT/'design/retained_genes.tsv').open('w') as table:
        table.write('gene\tstart_1based\tend_1based\tlength_bp\tusable_individuals\n')
        for g in genes:
            work=ROOT/'alignments'/g['locus_id'];qc=json.loads((work/'qc.json').read_text());stats.append(qc)
            if not qc['retained']:continue
            aa={r.id:str(r.seq) for r in SeqIO.parse(work/'coding_trimmed.fa','fasta')};n=qc['trimmed_bp']
            assert {len(v) for v in aa.values()}=={n} and n%3==0
            for sid in out:out[sid].append(aa.get(sid,'N'*n))
            table.write(f"{g['locus_id']}\t{offset+1}\t{offset+n}\t{n}\t{len(aa)}\n");offset+=n
    assert offset>0,'No genes passed five-species occupancy; do not run empty analysis'
    with (ROOT/'concatenated_full_CDS.fa').open('w') as f:
        for sid,seq in out.items():f.write('>'+sid+'\n'+''.join(seq)+'\n')
    report=dict(reference_single_copy_genes=len(genes),retained_genes=sum(r['retained'] for r in stats),aligned_full_coding_bp=offset,samples=len(rows),rejection_reasons=dict(Counter(r.get('reason') for r in stats if not r['retained'])),all_passing_genes_used=True,fourfold_only=False)
    (ROOT/'design/final_gene_counts.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
    md=Path('37_Mimulus_ortholog_calibrated_divergence_plan.md')
    if md.exists():
        block='<!-- FINAL_GENE_COUNTS -->\n'+f"Final alignment: **{report['retained_genes']:,} genes**, **{offset:,} coding bases**, 123 samples. Rejections: "+json.dumps(report['rejection_reasons'])+'.\n<!-- /FINAL_GENE_COUNTS -->'
        md.write_text(re.sub(r'<!-- FINAL_GENE_COUNTS -->.*?<!-- /FINAL_GENE_COUNTS -->',lambda m:block,md.read_text(),flags=re.S))
    (ROOT/'codon_partitions.nex').write_text('#nexus\nbegin sets;\n charset pos12 = 1-.\\3 2-.\\3;\n charset pos3 = 3-.\\3;\nend;\n')
if __name__=='__main__':
    if sys.argv[1]=='transpose':transpose()
    elif sys.argv[1]=='align':align(int(sys.argv[2]))
    elif sys.argv[1]=='assemble':assemble()
    else:raise ValueError(sys.argv)
