"""Exact current central sweep-window overlaps with release-matched gene functions."""
from pathlib import Path
import csv, gzip, json, hashlib, collections, bisect, re, urllib.parse

ROOT=Path(__file__).resolve().parents[1]
B=ROOT.parents[1]
REF=Path('/gpfs/gibbs/project/coughlan/shared/genomes/ref')
ANN=REF/'annotations'
PREFIX='Mguttatusvar_IM62_797_v3.1'
GROUPS=['coast_anc_node997','coast_der_node1057','north_anc_node672','north_der_node968','south_anc_node1145_noSCH','south_der_node1194']

def readrows(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))

def table(p, rows, fields=None):
    rows=list(rows)
    with p.open('w') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)

def fasta(p):
    with gzip.open(p,'rt') as f:
        header=None;seq=[]
        for line in f:
            if line.startswith('>'):
                if header:yield header,''.join(seq)
                header=line[1:].strip();seq=[]
            else:seq.append(line.strip())
        if header:yield header,''.join(seq)

def attrs(s):return {k:urllib.parse.unquote(v) for k,v in (x.split('=',1) for x in s.split(';') if '=' in x)}

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4194304),b''):h.update(b)
    return h.hexdigest()

def main():
    for d in ['results','inputs','proteins','design']:(ROOT/d).mkdir(parents=True,exist_ok=True)
    registry=B/'selection_scans/diploshic_active_group_results_20261110.json'
    rr=json.loads(registry.read_text())
    gff=ANN/(PREFIX+'.gene.gff3.gz');info=ANN/(PREFIX+'.annotation_info.txt')
    primary=ANN/(PREFIX+'.protein_primaryTranscriptOnly.fa.gz');full=ANN/(PREFIX+'.protein.fa.gz')
    defline=ANN/(PREFIX+'.defline.txt')
    fai=REF/'Mimulus_guttatus_var_IM62_v3.mainGenome.fasta.fai'
    lengths={x.split('\t')[0]:int(x.split('\t')[1]) for x in fai.read_text().splitlines()}
    genes={};transcripts={}
    with gzip.open(gff,'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            x=line.rstrip().split('\t')
            if len(x)!=9 or x[2] not in ['gene','mRNA']:continue
            a=attrs(x[8])
            if x[2]=='gene':
                gid=a['Name'];assert gid not in genes
                genes[gid]=dict(gene_id=gid,gff_gene_id=a['ID'],chrom=x[0],gene_start0=int(x[3])-1,gene_end0=int(x[4]),strand=x[6],previous_gene_identifier=a.get('ancestorIdentifier',''))
            else:transcripts[a['Name']]=dict(gene_id=a['Parent'].removesuffix('.v3.1'),chrom=x[0],start0=int(x[3])-1,end0=int(x[4]),longest=a.get('longest',''))
    records=readrows(info);byprotein={r['peptideName']:r for r in records}
    assert len(byprotein)==len(records)
    defs=collections.defaultdict(list)
    for line in defline.read_text().splitlines():
        a=line.split('\t',2)
        if len(a)==3:defs[a[0]].append(a[2])
    sequences={};primary_by_gene={};primary_headers={}
    for header,seq in fasta(primary):
        pid=header.split()[0];m=dict(re.findall(r'(\w+)=([^ ]+)',header));gid=m['locus'];tid=m['transcript']
        assert gid in genes and pid in byprotein and byprotein[pid]['locusName']==gid
        assert tid in transcripts and transcripts[tid]['gene_id']==gid
        assert transcripts[tid]['longest']=='1' and gid not in primary_by_gene
        assert seq and re.fullmatch('[A-Z*]+',seq)
        sequences[pid]=seq;primary_by_gene[gid]=pid;primary_headers[pid]=header
    assert set(primary_by_gene)==set(genes), 'Every annotation gene needs its release primary protein'
    for gid,g in genes.items():
        pid=primary_by_gene[gid];a=byprotein[pid];tid=a['transcriptName']
        g.update(primary_transcript_id=tid,primary_protein_id=pid,protein_length_aa=len(sequences[pid].rstrip('*')),Arabidopsis_id=a['Best-hit-arabi-name'],Arabidopsis_function=a['Best-hit-arabi-defline'],native_function=' | '.join(defs[tid]),GO=a['GO'],Pfam=a['Pfam'],Panther=a['Panther'],KO=a['KO'],KOG=a['KOG'],ec=a['ec'],annotation_source='Phytozome IM62 v3.1 supplied release; Arabidopsis best-hit annotation',Arabidopsis_orthology_confirmed=False)
    table(ROOT/'results/genome_gene_annotations.tsv',genes.values())
    table(ROOT/'results/all_transcript_annotations.tsv',records)
    grouped=collections.defaultdict(list)
    for g in genes.values():grouped[g['chrom']].append(g)
    for cc in grouped:grouped[cc].sort(key=lambda g:g['gene_start0'])
    starts={cc:[g['gene_start0'] for g in gg] for cc,gg in grouped.items()}
    scan=[];selected=[];overlaps=[];selected_ov=[];summaries=[];sources=[registry,gff,info,primary,full,defline,fai]
    for group in GROUPS:
        root=Path(rr['groups'][group]['root']);pred=root/'results/empirical_predictions.tsv';sources.append(pred)
        pp=readrows(pred);seen=set();group_scan=[];group_ov=[]
        for w in pp:
            chrom=w['chrom'];lo=int(w['target_start0']);hi=int(w['target_end0']);cls=w['predicted_class'];key=(chrom,lo,hi)
            assert key not in seen;seen.add(key)
            assert hi-lo==50000 and int(w['context_end0'])-int(w['context_start0'])==550000
            assert 0<=int(w['context_start0'])<lo<hi<int(w['context_end0'])<=lengths[chrom]
            assert abs(float(w['winning_score'])-max(float(w['prob_'+c]) for c in ['hard','neutral','soft','linkedHard','linkedSoft']))<1e-12
            x=dict(group=group,clade=group.split('_')[0],status=group.split('_')[1],window_id=f'{chrom}:{lo}-{hi}',chrom=chrom,target_start0=lo,target_end0=hi,context_start0=w['context_start0'],context_end0=w['context_end0'],sweep_class=cls,winning_score=w['winning_score'],prob_hard=w['prob_hard'],prob_soft=w['prob_soft'],min_callable_fraction=w['min_callable_fraction'],selected_central=cls in ['hard','soft'])
            candidates=grouped.get(chrom,[]);last=bisect.bisect_left(starts.get(chrom,[]),hi)
            hit=[g for g in candidates[:last] if g['gene_end0']>lo]
            x['overlapping_gene_count']=len(hit);scan.append(x);group_scan.append(x)
            if x['selected_central']:selected.append(x)
            for g in hit:
                overlap=min(hi,g['gene_end0'])-max(lo,g['gene_start0']);assert overlap>0
                q=dict(x,**{k:v for k,v in g.items() if k!='chrom'},overlap_bp=overlap,gene_fraction_overlapping=overlap/(g['gene_end0']-g['gene_start0']))
                overlaps.append(q);group_ov.append(q)
                if x['selected_central']:selected_ov.append(q)
        for cl in ['hard','soft','hard_or_soft']:
            ss=[w for w in group_scan if w['sweep_class'] in (['hard','soft'] if cl=='hard_or_soft' else [cl])]
            gg={x['gene_id'] for x in group_ov if x['sweep_class'] in (['hard','soft'] if cl=='hard_or_soft' else [cl])}
            summaries.append(dict(group=group,sweep_class=cl,windows=len(ss),windows_with_genes=sum(w['overlapping_gene_count']>0 for w in ss),windows_without_genes=sum(w['overlapping_gene_count']==0 for w in ss),unique_genes=len(gg),genes_with_protein=len(gg),genes_with_Arabidopsis_match=sum(bool(genes[g]['Arabidopsis_id']) for g in gg),genes_with_GO=sum(bool(genes[g]['GO']) for g in gg),genes_with_KO=sum(bool(genes[g]['KO']) for g in gg),eligible_scan_windows=len(group_scan),eligible_background_genes=len({q['gene_id'] for q in group_ov})))
    table(ROOT/'results/scan_windows.tsv',scan)
    table(ROOT/'results/selected_windows.tsv',selected)
    table(ROOT/'results/eligible_window_gene_overlaps.tsv',overlaps)
    table(ROOT/'results/gene_window_group_overlaps.tsv',selected_ov)
    table(ROOT/'results/group_gene_annotation_summary.tsv',summaries)
    allgenes=sorted({r['gene_id'] for r in selected_ov});gene_ass=[]
    for gid in allgenes:
        oo=[r for r in selected_ov if r['gene_id']==gid]
        gene_ass.append(dict(genes[gid],associated_groups=';'.join(g for g in GROUPS if any(x['group']==g for x in oo)),hard_groups=';'.join(g for g in GROUPS if any(x['group']==g and x['sweep_class']=='hard' for x in oo)),soft_groups=';'.join(g for g in GROUPS if any(x['group']==g and x['sweep_class']=='soft' for x in oo)),associated_window_coordinates=';'.join(sorted({x['window_id'] for x in oo})),group_window_associations=len(oo)))
    table(ROOT/'results/selected_genes_functions_groups.tsv',gene_ass)
    query_ids={primary_by_gene[g] for g in allgenes}
    with (ROOT/'proteins/sweep_genes_primary_proteins.faa').open('w') as f:
        for gid in allgenes:
            pid=primary_by_gene[gid];f.write('>'+primary_headers[pid]+'\n');seq=sequences[pid]
            for i in range(0,len(seq),80):f.write(seq[i:i+80]+'\n')
    with (ROOT/'proteins/sweep_genes_all_isoform_proteins.faa').open('w') as f:
        isoform_count=0
        for h,s in fasta(full):
            pid=h.split()[0];a=byprotein.get(pid)
            if a and a['locusName'] in set(allgenes):
                f.write('>'+h+'\n');isoform_count+=1
                for i in range(0,len(s),80):f.write(s[i:i+80]+'\n')
                if pid in query_ids:assert sequences[pid]==s
    # Independent brute-force check on a systematic sample across all chromosomes/groups.
    checked=0
    for w in scan[::73]:
        actual={q['gene_id'] for q in overlaps if q['group']==w['group'] and q['window_id']==w['window_id']}
        expected={g['gene_id'] for g in genes.values() if g['chrom']==w['chrom'] and g['gene_start0']<w['target_end0'] and g['gene_end0']>w['target_start0']}
        assert actual==expected;checked+=1
    assert len(selected)==sum(x['windows'] for x in summaries if x['sweep_class'] in ['hard','soft'])
    assert len(query_ids)==len(allgenes)
    hashes=[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in sources]
    (ROOT/'design/input_hashes.json').write_text(json.dumps(hashes,indent=2)+'\n')
    result=dict(state='annotation_complete_enrichment_separate',all_reference_genes=len(genes),release_transcripts=len(records),primary_proteins=len(primary_by_gene),eligible_group_windows=len(scan),selected_group_windows=len(selected),unique_selected_coordinates=len({x['window_id'] for x in selected}),selected_gene_window_group_links=len(selected_ov),unique_selected_genes=len(allgenes),selected_genes_with_Arabidopsis_match=sum(bool(genes[g]['Arabidopsis_id']) for g in allgenes),selected_genes_with_GO=sum(bool(genes[g]['GO']) for g in allgenes),extracted_primary_proteins=len(query_ids),extracted_isoform_proteins=isoform_count,independent_bruteforce_window_checks=checked,no_winning_score_cutoff=True,central_window_bp=50000,context_bp_not_used_for_gene_overlap=550000,Arabidopsis_matches_are_release_best_hits_not_validated_orthologs=True)
    (ROOT/'results/annotation_completion.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))

if __name__=='__main__':main()
