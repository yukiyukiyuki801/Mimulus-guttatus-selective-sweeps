#!/usr/bin/env python3
"""Restored-taxon fourfold topology and calibrated full-gene fixed-topology dating.

The original candidate labels are audited, not assumed to identify species.
Old stopped runs and their checkpoints are never modified or resumed.
"""
from pathlib import Path
from collections import Counter, defaultdict
import csv, copy, fcntl, gzip, hashlib, importlib.util, io, json, math, os, re
import shutil, signal, subprocess, sys, time, xml.etree.ElementTree as E
import numpy as np
from Bio import Phylo, SeqIO
from Bio.Phylo.BaseTree import Clade, Tree

BASE = Path(os.environ.get('CH4_BASE', Path.cwd())).resolve()
PARENT = BASE/'phylogeny_dating/recent_guttatus_coalescent_20261023'
ROOT = PARENT/'restored_taxa_fixed_topology_20261030'
PREV = PARENT/'starbeast3_random500_porch'
OLD = PARENT/'all_genes_full_CDS'
SOFT = PARENT/'software'
PY = SOFT/'whatshap_env/bin/python'
DPY = SOFT/'diagnostics_env/bin/python'
SCRIPT = ROOT/'software/932_fixed_topology_calibrated_phylogeny.py'
META = BASE/'metadata/939_with_population_names_with_adaptive_5_zone.reclassified.corrected_guttatus662.csv'
REF = PARENT/'multireference/mapping_references/Mimulus_guttatus_IM62/genome.fa'
IUPAC = {frozenset(k):v for k,v in [('AC','M'),('AG','R'),('AT','W'),('CG','S'),('CT','Y'),('GT','K')]}
ANCHORS = ['LVR_abra2.bam','SOP12_abra2.bam','ICE10_abra2.bam','SAB1_abra2.bam','SAB19_abra2.bam']

def read(p): return json.loads(Path(p).read_text())
def rows(p): return list(csv.DictReader(Path(p).open(), delimiter='\t'))
def write(p, d):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);q=p.with_suffix(p.suffix+'.tmp')
    q.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n');q.replace(p)
def table(p, rr):
    rr=list(rr);assert rr,p
    with Path(p).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rr)
def load(path, name):
    sp=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);return m
def stopped():
    if (ROOT/'design/USER_STOPPED.json').exists():raise SystemExit('Stopped by user; no continuation')
def status(state, **kw):
    write(ROOT/'results/workflow_status.json',dict(state=state,updated_unix=time.time(),**kw))
    record=dict(active_directory=str(ROOT),state=state,updated_unix=time.time(),results_final=False);record.update(kw)
    write(PARENT/'current_phylogeny.json',record)
    marker='<!-- RESTORED_CALIBRATED_PHYLOGENY_CURRENT_STATUS -->';end='<!-- /RESTORED_CALIBRATED_PHYLOGENY_CURRENT_STATUS -->'
    block=marker+'\n## Restored calibration taxa and fixed-topology dating: current stage\n\n'+state+'\n\n'+json.dumps(kw,indent=2)+'\n\nWorking directory: `phylogeny_dating/recent_guttatus_coalescent_20261023/restored_taxa_fixed_topology_20261030/`. Methods and decisions: [37_Mimulus_ortholog_calibrated_divergence_plan.md](37_Mimulus_ortholog_calibrated_divergence_plan.md). Previous Porch-only chains remain stopped.\n'+end+'\n\n'
    lock=BASE/'selection_scans/diploshic_native_groups_20261030/.current_methods.lock'
    with lock.open('a') as h:
        fcntl.flock(h,fcntl.LOCK_EX)
        for name in ['37_Mimulus_ortholog_calibrated_divergence_plan.md','20_current_chapter_results_summary.md','21_progress_report_analysis_inventory.md']:
            p=BASE/name;s=p.read_text()
            if marker in s:
                i=s.index(marker);j=s.index(end,i)+len(end);s=s[:i]+s[j:]
            p.write_text(block+s.lstrip())
def submit(label, mode, dep=None, array=None, cpus=2, mem=16, hours=24, modules='', diagnostic=False):
    stopped();p=ROOT/'software'/(label+'.sbatch')
    p.write_text(f'''#!/bin/bash
#SBATCH --job-name=mim_restore_{label}
#SBATCH --partition=day,ycga
#SBATCH --time={hours:02d}:00:00
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem={mem}G
set -euo pipefail
cd {BASE}
module purge
{modules}
export CH4_BASE={BASE}
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export LD_LIBRARY_PATH="/vast/palmer/apps/avx2/software/beagle-lib/4.0.0-GCC-12.2.0/lib:${{LD_LIBRARY_PATH:-}}"
{DPY if diagnostic else PY} -I -B {SCRIPT} {mode}
''')
    subprocess.run(['bash','-n',str(p)],check=True)
    cmd=['sbatch','--parsable','--output='+str(ROOT/'logs'/(label+'_%A_%a.out')),'--error='+str(ROOT/'logs'/(label+'_%A_%a.err'))]
    if dep:cmd+=['--dependency=afterok:'+str(dep)]
    if array:cmd+=['--array='+str(array)]
    job=subprocess.check_output(cmd+[str(p)],text=True).strip().split(';')[0]
    with (ROOT/'design/jobs.jsonl').open('a') as f:f.write(json.dumps(dict(job=job,label=label,mode=mode,dependency=dep,array=array,cpus=cpus,mem_GB=mem,time=time.time()))+'\n')
    return job

def prepare():
    assert not (ROOT/'design/submission.json').exists(),'Already submitted'
    for d in ['design','software','logs','results','IQTREE','calls','sequences','unaligned','alignments','BEAST2','StarBEAST3']:(ROOT/d).mkdir(parents=True,exist_ok=True)
    meta=list(csv.DictReader(META.open()));bybam={r['BAM']:r for r in meta}
    lineages=rows(BASE/'iqtree_plus_porch/clade_annotation/herodotools_lineages/iqtree_herodotools_sample_lineage_annotation.tsv')
    basal=[r for r in lineages if r['iqtree_topology_group']=='basal_southern']
    assert len(basal)==5 and {r['lineage_clade'] for r in basal}=={'S_node666'}
    table(ROOT/'design/excluded_basal_southern.tsv',basal)
    excluded={r['BAM'] for r in basal}
    core=[r for r in lineages if r['BAM'] not in excluded]
    assert len(core)==657
    # All nominal candidates enter the identity audit, including PCA-only calls.
    other=[r for r in meta if r['final_classification'] in ['TILI','MINOR','CAESPITOSA']]
    assert Counter(r['final_classification'] for r in other)==Counter(TILI=59,MINOR=15,CAESPITOSA=8)
    audit=[]
    for r in sorted(core+other,key=lambda x:x['BAM']):
        m=bybam[r['BAM']];gut=r['BAM'] in {x['BAM'] for x in core}
        audit.append(dict(sequence_id=f'q{len(audit)+1:04d}',sample_id=r['BAM'],species_label='guttatus' if gut else m['final_classification'],population_group=r.get('lineage_clade',''),broad_clade=r.get('broad_clade',''),PopCode=m['PopCode'],original_species_identification=m['original_species_identification'],pca_revised_id=m['pca_revised_id'],fastmixture_revised_id=m['fastmixture_revised_id'],identity_anchor=r['BAM'] in ANCHORS))
    audit.append(dict(sequence_id='Porch',sample_id='Porch',species_label='PORCH',population_group='PORCH',broad_clade='',PopCode='Porch',original_species_identification='Erythranthe glabrata',pca_revised_id='',fastmixture_revised_id='',identity_anchor=False))
    assert len(audit)==740 and len({r['sample_id'] for r in audit})==740
    table(ROOT/'design/identity_audit_samples.tsv',audit)
    prev=rows(PREV/'design/samples.tsv');byaudit={r['sample_id']:r for r in audit};dating=[]
    for r in prev:
        if r['species_label']=='guttatus' and r['sample_id'] not in excluded:
            z=dict(r);z['source_sequence_id']=r['sequence_id'];z['sequence_id']=byaudit[r['sample_id']]['sequence_id'];dating.append(z)
    assert len(dating)==106 and len({r['population_group'] for r in dating})==22
    table(ROOT/'design/guttatus_dating_samples.tsv',dating)
    for r in other:
        bam=Path('/gpfs/ycga/project/coughlan/shared/hutchinson2025/realigned')/r['BAM']
        assert bam.exists() and Path(str(bam)+'.bai').exists(),bam
    # This first stage only audits identity/topology; full-CDS data are used for dating.
    settings=dict(analysis='Fourfold SNP topology audit then fixed-topology full-gene dating',audit_counts=dict(Counter(r['species_label'] for r in audit)),guttatus_dating_individuals=106,guttatus_operational_clades=22,removed_lineage='S_node666',remove_only_listed_BDR_TCR_samples=True,retain_northern_TCR=True,tilingii_reference_anchors=ANCHORS,nominal_TILI_conflict='52 PCA-only TILI calls have fastmixture guttatus; do not use those labels as calibration evidence',IQTREE_site_panel='Exact120365 LD-pruned fourfold coordinates from original shared SNP tree',IQTREE_model='GTR+F+ASC+R4 for retained variable sites; 1000 ultrafast bootstraps and SH-aLRT',IQTREE_outgroup='Porch',dating_site_class='500 full aligned and codon-trimmed single-copy gene loci; not fourfold-only',gene_random_order='Existing Porch orthology SHA256 rank by reference gene, extended as needed',gene_occupancy='Every sampled species present per retained gene, at least one individual/species; individual missingness allowed',fixed_guttatus_topology='Old SNP topology induced on retained samples and clades; new IQTREE defines between-species backbone',mutation_rate_reference=1.5e-8,generation_years=1,calibrations=[dict(node='guttatus versus tilingii/minor/caespitosa complexes, excluding Porch',median_Ma=.674,log_SD=.5),dict(node='tilingii versus minor/caespitosa complex',median_Ma=.382,log_SD=.35)],soft_age_priors=True,calibration_source='https://doi.org/10.1111/evo.14105',calibration_caveat='Same published rate-based source; correlated secondary estimates, not independent fossils. Widths analyst-broadened. No age assigned to Porch root.',dating_chains=3,cores_per_chain=32,engine_selection='Compare actual full500-gene fixed-topology BEAST2 and StarBEAST3 performance; models have distinct estimands, record selected engine and uncertainty',previous_stopped_runs_untouched=True)
    write(ROOT/'design/settings.json',settings)
    shutil.copy2(BASE/'scripts/932_fixed_topology_calibrated_phylogeny.py',SCRIPT)
    for n in ['716_export_full_gene_sample.py','718_full_gene_alignment.py','848_prepare_starbeast500.py','720_build_full_CDS_beast.py']:shutil.copy2(BASE/'scripts'/n,ROOT/'software'/n)
    trim=ROOT/'software/trimal_source/source';trim.mkdir(parents=True,exist_ok=True)
    if not (trim/'trimal').exists():(trim/'trimal').symlink_to(OLD/'software/trimal_source/source/trimal')
    j=submit('fourfold','fourfold',cpus=8,mem=32,modules='module load BCFtools/1.21-GCC-13.3.0')
    k=submit('IQTREE','iqtree',dep=j,cpus=32,mem=120,modules='module load IQ-TREE/2.1.2-gompi-2020b')
    c=submit('topology_and_genes','topology',dep=k,mem=16)
    write(ROOT/'design/submission.json',dict(fourfold=j,IQTREE=k,topology_and_full_gene_continuation=c))
    status('fourfold_audit_submitted',jobs=dict(fourfold=j,IQTREE=k,topology=c),dating_engine_not_yet_selected=True)
    print(j,k,c,flush=True)

def fourfold():
    import pysam
    audit=rows(ROOT/'design/identity_audit_samples.tsv');other=[r for r in audit if r['species_label'] not in ['guttatus','PORCH']]
    source=BASE/'hutchinson_allsites.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf.gz'
    with pysam.VariantFile(str(source)) as f:assert {r['sample_id'] for r in other}<=set(f.header.samples)
    sites=BASE/'inputs_4fold_ldpruned/sites/guttatus.filtered.4fold.qc.ldpruned.sites.tsv'
    coord=[tuple(l.split()) for l in sites.read_text().splitlines()];assert len(coord)==120365 and len(set(coord))==len(coord)
    idx={k:i for i,k in enumerate(coord)};out={r['sample_id']:bytearray(b'N'*len(coord)) for r in other}
    keep=ROOT/'design/other_samples.txt';keep.write_text(''.join(r['sample_id']+'\n' for r in other));v=ROOT/'IQTREE/other_fourfold.vcf.gz'
    if not v.exists():subprocess.run(['bcftools','view','--threads','8','-S',str(keep),'-R',str(sites),'-Oz','-o',str(v),str(source)],check=True)
    if not Path(str(v)+'.csi').exists():subprocess.run(['bcftools','index','-f',str(v)],check=True)
    seen=set();duplicate=set();noncanonical=set();outside=0
    with pysam.VariantFile(str(v)) as vf:
        for rec in vf:
            key=(rec.contig,str(rec.pos))
            # Region queries can return overlapping indels whose starts are not
            # in the requested SNP list. Never treat those as target positions.
            if key not in idx:outside+=1;continue
            if key in seen:duplicate.add(key);continue
            seen.add(key)
            if any(len(x)!=1 or x not in 'ACGT' for x in rec.alleles):noncanonical.add(key);continue
            for sid in out:
                ss=rec.samples[sid];gt=ss.get('GT')
                if not gt or None in gt:continue
                if ss.get('DP') is not None and ss['DP']<3:continue
                aa={rec.alleles[x] for x in gt};b=next(iter(aa)) if len(aa)==1 else IUPAC.get(frozenset(aa),'N');out[sid][idx[key]]=ord(b)
    # Original ingroup and Porch sequences already use exactly these coordinates.
    oldf=BASE/'iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.same_sites_as_pca_fastmixture.min0.fasta'
    old={r.id:str(r.seq).upper() for r in SeqIO.parse(oldf,'fasta')}
    # The historical alignment contains repeated VCF coordinates as separate
    # columns (120381 columns versus120365 unique requested positions). Recover
    # its exact column order from its own VCF, then map explicitly by position.
    column_file=ROOT/'design/original_alignment_columns.tsv'
    if not column_file.exists():
        original_vcf=BASE/'iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.same_sites_as_pca_fastmixture.vcf.gz'
        with column_file.open('w') as f:subprocess.run(['bcftools','query','-f','%CHROM\t%POS\n',str(original_vcf)],stdout=f,check=True)
    original_columns=[tuple(l.split()) for l in column_file.read_text().splitlines()]
    assert {len(s) for s in old.values()}=={len(original_columns)}
    original_indices={};original_duplicates=set()
    for j,key in enumerate(original_columns):
        if key in original_indices:original_duplicates.add(key)
        else:original_indices[key]=j
    assert set(coord)<=set(original_indices),'Historical alignment lacks requested original coordinates'
    gather=[original_indices[key] for key in coord]
    duplicate.update(original_duplicates&set(idx))
    seqs={};qc=[]
    for r in audit:
        sid=r['sample_id']
        if sid in out:seq=out[sid].decode()
        else:
            choices=[sid,sid.removesuffix('.bam'),sid.removesuffix('_abra2.bam')]
            matches=[old[x] for x in choices if x in old];assert matches,sid;assert len(set(matches))==1
            seq=''.join(matches[0][j] for j in gather)
        assert len(seq)==len(coord),(sid,len(seq))
        assert seq.count('N')<len(seq),('No observed fourfold genotype',sid)
        seqs[r['sequence_id']]=seq;qc.append(dict(sequence_id=r['sequence_id'],sample_id=sid,species_label=r['species_label'],missing_fraction=seq.count('N')/len(seq)))
    # Remove invariant/constant-compatible columns before +ASC, retaining ambiguity.
    masks={b:1<<i for i,b in enumerate('ACGT')}
    for aa,b in IUPAC.items():masks[b]=sum(masks[x] for x in aa)
    masks['N']=15;masks['-']=15;masks['?']=15
    common=np.full(len(coord),15,dtype=np.uint8)
    for seq in seqs.values():common &= np.array([masks[x] for x in seq],dtype=np.uint8)
    ambiguous_coordinates=duplicate|noncanonical
    usable=np.ones(len(coord),dtype=bool)
    for key in ambiguous_coordinates:usable[idx[key]]=False
    keepcols=np.where((common==0)&usable)[0];assert len(keepcols)>10000
    with (ROOT/'IQTREE/fourfold_variable.fa').open('w') as f:
        for sid,seq in seqs.items():f.write('>'+sid+'\n'+''.join(seq[i] for i in keepcols)+'\n')
    table(ROOT/'results/fourfold_sample_QC.tsv',qc)
    if ambiguous_coordinates:table(ROOT/'results/excluded_ambiguous_fourfold_coordinates.tsv',[dict(chrom=k[0],position=k[1],duplicate_record=k in duplicate,noncanonical_record=k in noncanonical) for k in sorted(ambiguous_coordinates,key=lambda x:(x[0],int(x[1])))])
    write(ROOT/'results/fourfold_input.json',dict(samples=len(seqs),original_fourfold_coordinates=len(coord),retained_variable_columns=len(keepcols),removed_constant_compatible=int((common!=0).sum()),excluded_duplicate_coordinates=len(duplicate),excluded_noncanonical_coordinates=len(noncanonical),outside_target_overlapping_records_ignored=outside,ambiguous_coordinate_policy='Exclude entire coordinate in all740 samples, never choose a duplicate record',observed_outgroup_source_coordinates=len(seen),original_ingroup_and_Porch_sequences_reused=True,ancestral_state_or_reference_fill=False,ASC_caveat='ASC corrects excluded constant sites, not the original ingroup MAF/LD ascertainment; topology-only use'))
    status('fourfold_inputs_ready',samples=len(seqs),sites=len(keepcols))

def iqtree():
    binary=shutil.which('iqtree2') or shutil.which('iqtree');assert binary
    cmd=[binary,'-s',str(ROOT/'IQTREE/fourfold_variable.fa'),'-m','GTR+F+ASC+R4','-nt','32','-bb','1000','-alrt','1000','-o','Porch','-seed','20261030','-pre',str(ROOT/'IQTREE/restored_fourfold')]
    write(ROOT/'design/IQTREE_command.json',dict(command=cmd));subprocess.run(cmd,check=True)
    assert (ROOT/'IQTREE/restored_fourfold.treefile').exists()

def clades(tree, subset=None):
    subset=set(subset) if subset is not None else {x.name for x in tree.get_terminals()}
    return {frozenset(x.name for x in n.get_terminals()) & subset for n in tree.get_nonterminals() if 1<len(set(x.name for x in n.get_terminals())&subset)<len(subset)}

def topology():
    audit=rows(ROOT/'design/identity_audit_samples.tsv');byid={r['sequence_id']:r for r in audit};bybam={r['sample_id']:r for r in audit}
    t=Phylo.read(ROOT/'IQTREE/restored_fourfold.treefile','newick');assert {x.name for x in t.get_terminals()}==set(byid);t.root_with_outgroup('Porch')
    anchors=[bybam[s]['sequence_id'] for s in ANCHORS]
    sure=anchors+[r['sequence_id'] for r in audit if r['species_label'] in ['MINOR','CAESPITOSA']]
    complex_node=t.common_ancestor(sure);members={x.name for x in complex_node.get_terminals()}
    intrusion=[byid[x] for x in members if byid[x]['species_label'] in ['guttatus','PORCH']]
    if intrusion:
        write(ROOT/'results/identity_review_needed.json',dict(reason='Calibration reference complex contains core guttatus or Porch; do not force calibration',intruding_samples=intrusion));status('identity_review_needed');raise RuntimeError('Reference-complex topology needs identity review; calibrations not launched')
    til=[r for r in audit if r['species_label']=='TILI' and r['sequence_id'] in members]
    assert set(anchors)<={r['sequence_id'] for r in til}
    classified=[]
    for r in audit:
        if r['species_label']=='TILI':classified.append(dict(**r,dating_identity='TILINGII' if r in til else 'excluded_nominal_TILI_outside_reference_complex',reason='Membership in reference-supported tilingii/minor/caespitosa complex; labels alone not sufficient'))
    table(ROOT/'results/tilingii_identity_audit.tsv',classified)
    table(ROOT/'results/calibration_complex_members.tsv',[byid[x] for x in sorted(members)])
    samples=rows(ROOT/'design/guttatus_dating_samples.tsv')
    for r in audit:
        if r['species_label'] in ['MINOR','CAESPITOSA'] or r in til or r['species_label']=='PORCH':
            label='TILI' if r in til else r['species_label'];pop='TILINGII' if r in til else label
            bam=BASE/'iqtree_ortholog_validation/porch_alignment/Porch_clean_q20_sorted_dedup_abra2.bam' if label=='PORCH' else Path('/gpfs/ycga/project/coughlan/shared/hutchinson2025/realigned')/r['sample_id']
            samples.append(dict(task_id='',sequence_id=r['sequence_id'],sample_id=r['sample_id'],species_label=label,population_group=pop,broad_clade='',PopCode=r['PopCode'],bam_path=str(bam),bai_path=str(bam)+'.bai',source_sequence_id='Porch' if label=='PORCH' else ''))
    # Homogeneous manifests preserve exact source-to-output identity mapping.
    fields=['task_id','sequence_id','sample_id','species_label','population_group','broad_clade','PopCode','bam_path','bai_path','source_sequence_id']
    samples=[{k:r.get(k,'') for k in fields} for r in samples]
    for i,r in enumerate(samples,1):r['task_id']=str(i)
    table(ROOT/'design/samples.tsv',samples)
    ids={r['sequence_id'] for r in samples};guts={r['sequence_id'] for r in samples if r['species_label']=='guttatus'}
    qt=copy.deepcopy(t)
    for leaf in list(qt.get_terminals()):
        if leaf.name not in ids:qt.prune(leaf)
    # Prune old individual SNP topology to exactly retained guttatus individuals.
    old=Phylo.read(BASE/'iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.rooted_porch.remove5_contamination.contree','newick')
    canon={r['sample_id']:r['sequence_id'] for r in samples if r['species_label']=='guttatus'}
    for r in samples:
        if r['species_label']=='guttatus':canon[r['sample_id'].removesuffix('.bam')]=r['sequence_id']
    for leaf in list(old.get_terminals()):
        if leaf.name not in canon:old.prune(leaf)
        else:leaf.name=canon[leaf.name]
    assert {x.name for x in old.get_terminals()}==guts
    newgut=qt.common_ancestor(guts)
    assert {x.name for x in newgut.get_terminals()}==guts,'Corrected core guttatus is not monophyletic; inspect new tree before grafting'
    differences=len(clades(qt,guts)^clades(old,guts))
    parent={c:n for n in qt.find_clades() for c in n.clades};p=parent[newgut];i=p.clades.index(newgut);old.root.branch_length=newgut.branch_length;p.clades[i]=old.root
    assert clades(qt,guts)==clades(old,guts)
    Phylo.write(t,ROOT/'IQTREE/audit_rooted_Porch.nwk','newick')
    Phylo.write(qt,ROOT/'design/fixed_individual_topology.nwk','newick')
    # Collapse operational groups on the fixed individual tree for MSC dating.
    pop={r['sequence_id']:r['population_group'] for r in samples}
    def collapse(n):
        groups={pop[x.name] for x in n.get_terminals()}
        if len(groups)==1:return Clade(name=next(iter(groups)))
        return Clade(clades=[collapse(c) for c in n.clades])
    species=Tree(root=collapse(qt.root));ptips=[x.name for x in species.get_terminals()]
    if len(ptips)!=len(set(ptips)):
        write(ROOT/'results/species_monophyly_issue.json',dict(repeated_groups=[g for g,n in Counter(ptips).items() if n>1],MSC_available=False))
    else:Phylo.write(species,ROOT/'design/fixed_species_topology.nwk','newick')
    write(ROOT/'results/topology_decision.json',dict(audit_tips=len(audit),dating_tips=len(samples),dating_species_counts=dict(Counter(r['species_label'] for r in samples)),old_guttatus_induced_topology_enforced=True,rooted_internal_clade_symmetric_difference=differences,calibration_taxa_selected_from_observed_complex=True,outgroup='Porch',MSC_topology_available=len(ptips)==len(set(ptips))))
    # Reuse the existing orthology pool and raw observed guttatus/Porch CDS.
    pool=read(PREV/'design/eligible_gene_pool.json')['loci'];panel=pool[:2000]
    assert len(panel)>=1000
    write(ROOT/'design/full_gene_panel.json',dict(loci=panel,candidates=len(panel),all_coding_positions=True,source_orthology=str(PREV/'design/eligible_gene_pool.json'),single_copy_scope='Original4 reference genomes plus Porch projected proteins; new read samples do not independently verify genomic copy number'))
    merged=[]
    for c,s,e in sorted({(e['chrom'],e['start_1based']-1,e['end_1based']) for g in panel for e in g['exons']}):
        if merged and merged[-1][0]==c and s<=merged[-1][2]:merged[-1]=(c,merged[-1][1],max(e,merged[-1][2]))
        else:merged.append((c,s,e))
    (ROOT/'design/full_gene_regions.bed').write_text(''.join(f'{c}\t{s}\t{e}\n' for c,s,e in merged))
    extra=[r['task_id'] for r in samples if r['species_label'] not in ['guttatus','PORCH']]
    j=submit('full_gene_calls','call',array=','.join(extra),cpus=2,mem=8,modules='module load BCFtools/1.21-GCC-13.3.0')
    k=submit('transpose','transpose',dep=j,mem=32)
    write(ROOT/'design/gene_submission.json',dict(calls=j,transpose=k,new_samples=len(extra),candidate_genes=len(panel)))
    status('full_gene_calls_submitted',jobs=dict(calls=j,transpose=k),dating_samples=len(samples),tilingii_samples=len(til),guttatus_topology_fixed=True)

def call():
    import pysam
    r=next(x for x in rows(ROOT/'design/samples.tsv') if x['task_id']==os.environ['SLURM_ARRAY_TASK_ID']);sid=r['sequence_id'];d=ROOT/'calls'/sid;d.mkdir(exist_ok=True);bcf=d/'all_sites.bcf'
    fingerprint=hashlib.sha256((ROOT/'design/full_gene_panel.json').read_bytes()).hexdigest()
    stamp=d/'called_panel.json'
    if not Path(str(bcf)+'.csi').exists() or not stamp.exists() or read(stamp).get('panel_sha256')!=fingerprint:
        tmp=d/'all_sites.new.bcf'
        with (d/'calling.stderr').open('w') as err:
            a=subprocess.Popen(['bcftools','mpileup','-Ou','-f',str(REF),'-R',str(ROOT/'design/full_gene_regions.bed'),'-q','30','-Q','20','-d','10000','-a','FORMAT/DP,FORMAT/AD',r['bam_path']],stdout=subprocess.PIPE,stderr=err)
            b=subprocess.run(['bcftools','call','-m','-P','.01','-f','GQ','-Ob','-o',str(tmp)],stdin=a.stdout,stderr=err);a.stdout.close();ac=a.wait();assert ac==0 and b.returncode==0,(ac,b.returncode)
        subprocess.run(['bcftools','index','-f',str(tmp)],check=True)
        tmp.replace(bcf);Path(str(tmp)+'.csi').replace(Path(str(bcf)+'.csi'))
        write(stamp,dict(panel_sha256=fingerprint,candidate_genes=read(ROOT/'design/full_gene_panel.json')['candidates']))
    counts=Counter()
    with pysam.VariantFile(str(bcf)) as f:
        assert len(f.header.samples)==1
        for x in f:
            dp=next(iter(x.samples.values())).get('DP') or 0
            if dp>0:counts[dp]+=1
    total=sum(counts.values());assert total>0;acc=0
    for dp,n in sorted(counts.items()):
        acc+=n
        if acc>=total*.5:med=dp;break
    cap=2.5*med;write(d/'ortholog_sequences.json',dict(maximum_depth=cap,median_positive_coding_depth=med,observed_sites=total))
    exporter=load(ROOT/'software/716_export_full_gene_sample.py','full_export');exporter.ROOT=ROOT;exporter.MULTI=ROOT
    # Exporter uses row index, which is identical to the frozen task_id.
    old=sys.argv;sys.argv=[old[0],r['task_id']]
    try:exporter.main()
    finally:sys.argv=old

def transpose():
    panel=read(ROOT/'design/full_gene_panel.json')['loci'];samples=rows(ROOT/'design/samples.tsv');text={g['gene']:[] for g in panel}
    for r in samples:
        label=r['species_label']
        if label=='guttatus':path=OLD/'sequences'/(r['source_sequence_id']+'.fa.gz');key='source_locus_id'
        elif label=='PORCH':path=PREV/'porch_calls/sequences/Porch.fa.gz';key='IM62_normalized_gene'
        else:path=ROOT/'sequences'/(r['sequence_id']+'.fa.gz');key='gene'
        lookup={g[key]:g for g in panel}
        with gzip.open(path,'rt') as f:
            for rec in SeqIO.parse(f,'fasta'):
                g=lookup.get(rec.id)
                if g is None:continue
                seq=str(rec.seq).upper();assert len(seq)==g['length'],(r['sequence_id'],g['gene'])
                if seq.count('N')/len(seq)<=.2:text[g['gene']].append('>'+r['sequence_id']+'\n'+seq+'\n')
    for gene,seq in text.items():(ROOT/'unaligned'/(gene+'.fa')).write_text(''.join(seq))
    j=submit('align_full_genes','align',array=f'1-{math.ceil(len(panel)/100)}',cpus=2,mem=8,modules='module load MAFFT/7.526-GCC-13.3.0-with-extensions')
    k=submit('select_and_build_dating','assemble',dep=j,mem=48)
    write(ROOT/'design/alignment_submission.json',dict(alignment=j,selection_and_dating=k))
    status('full_gene_alignment_submitted',jobs=dict(alignment=j,selection_and_dating=k))

def align():
    m=load(ROOT/'software/718_full_gene_alignment.py','align_restored');m.ROOT=ROOT;m.align(int(os.environ['SLURM_ARRAY_TASK_ID']))

def assemble():
    panel=read(ROOT/'design/full_gene_panel.json')['loci'];samples=rows(ROOT/'design/samples.tsv');good=[];reasons=Counter()
    for g in panel:
        q=read(ROOT/'alignments'/g['gene']/'qc.json')
        if q['retained']:good.append(g)
        else:reasons[q['reason']]+=1
    write(ROOT/'results/alignment_QC.json',dict(candidates=len(panel),passing=len(good),rejections=dict(reasons)))
    if len(good)<500:
        expand_candidates();return
    chosen=good[:500];table(ROOT/'design/selected_gene_metadata.tsv',[dict(gene=g['gene'],reference_gene=g['reference_gene'],chrom=g['chrom'],length_bp=read(ROOT/'alignments'/g['gene']/'qc.json')['trimmed_bp']) for g in chosen])
    cat={s['sequence_id']:[] for s in samples};stats=[]
    for g in chosen:
        qq=read(ROOT/'alignments'/g['gene']/'qc.json');seq={r.id:str(r.seq) for r in SeqIO.parse(ROOT/'alignments'/g['gene']/'coding_trimmed.fa','fasta')};n=qq['trimmed_bp']
        for sid in cat:cat[sid].append(seq.get(sid,'N'*n))
        stats.append(dict(gene=g['gene'],reference_gene=g['reference_gene'],chrom=g['chrom'],start_1based=min(e['start_1based'] for e in g['exons']),length_bp=n,usable_individuals=len(seq)))
    table(ROOT/'design/retained_genes.tsv',stats)
    with (ROOT/'concatenated_full_CDS.fa').open('w') as f:
        for sid,seq in cat.items():
            full=''.join(seq);assert full.count('N')<len(full),(sid,'Missing in all selected genes');f.write('>'+sid+'\n'+full+'\n')
    write(ROOT/'results/final_gene_counts.json',dict(genes=500,full_CDS_bp=sum(r['length_bp'] for r in stats),samples=len(samples),species_counts=dict(Counter(s['species_label'] for s in samples)),occupancy='All5species present per gene; each species at least1 usable individual',fourfold_only=False))
    build_models()

def expand_candidates():
    previous=read(ROOT/'design/full_gene_panel.json');pool=read(PREV/'design/eligible_gene_pool.json')['loci'];oldn=previous['candidates'];newn=min(oldn+2000,len(pool))
    if newn==oldn:
        status('insufficient_complete_genes_after_entire_orthology_pool',candidate_genes=oldn,required_genes=500)
        raise RuntimeError('Entire single-copy pool exhausted; do not reduce target or species occupancy')
    panel=pool[:newn];write(ROOT/'design/full_gene_panel.json',dict(previous,loci=panel,candidates=newn))
    merged=[]
    for c,s,e in sorted({(e['chrom'],e['start_1based']-1,e['end_1based']) for g in panel for e in g['exons']}):
        if merged and merged[-1][0]==c and s<=merged[-1][2]:merged[-1]=(c,merged[-1][1],max(e,merged[-1][2]))
        else:merged.append((c,s,e))
    (ROOT/'design/full_gene_regions.bed').write_text(''.join(f'{c}\t{s}\t{e}\n' for c,s,e in merged))
    # Depth-cap estimates are recomputed on the larger panel. Realign all loci
    # from the corresponding fresh sequences; no mixed observation versions.
    (ROOT/'alignments').rename(ROOT/f'alignments_before_expansion_{oldn}')
    (ROOT/'alignments').mkdir()
    samples=rows(ROOT/'design/samples.tsv');extra=[r['task_id'] for r in samples if r['species_label'] not in ['guttatus','PORCH']]
    j=submit('full_gene_calls_'+str(newn),'call',array=','.join(extra),cpus=2,mem=8,modules='module load BCFtools/1.21-GCC-13.3.0')
    k=submit('transpose_'+str(newn),'transpose',dep=j,mem=32)
    write(ROOT/'design/gene_submission.json',dict(calls=j,transpose=k,candidate_genes=newn,expanded_from=oldn))
    status('gene_pool_expanded_to_preserve_500_complete_genes',candidate_genes=newn,jobs=dict(calls=j,transpose=k))

def dated_initial(tree, samples, species=False):
    """Positive ultrametric starting lengths, not fixed dating estimates."""
    if species:
        gut={r['population_group'] for r in samples if r['species_label']=='guttatus'}
        til={r['population_group'] for r in samples if r['species_label'] in ['TILI','MINOR','CAESPITOSA']}
    else:
        gut={r['sequence_id'] for r in samples if r['species_label']=='guttatus'}
        til={r['sequence_id'] for r in samples if r['species_label'] in ['TILI','MINOR','CAESPITOSA']}
    a=tree.common_ancestor(gut|til);b=tree.common_ancestor(til)
    assert a is not tree.root and b is not a,'Porch root/calibration nodes must be distinct'
    assert {x.name for x in a.get_terminals()}==gut|til
    assert {x.name for x in b.get_terminals()}==til
    anchors={tree.root:2.,a:.674,b:.382};heights={}
    def place(n, upper):
        h=anchors.get(n,upper) if n.clades else 0.;heights[n]=h
        for c in n.clades:place(c,h*.75)
    place(tree.root,2.)
    for n in tree.find_clades():
        n.confidence=None
        for c in n.clades:
            assert heights[n]>heights[c],(heights[n],heights[c]);c.branch_length=heights[n]-heights[c]
    tree.root.branch_length=0.
    s=io.StringIO();Phylo.write(tree,s,'newick',format_branch_length='%1.12f');return s.getvalue().strip()

def add_calibrations(prior, trace, treeid, samples, util, species=False):
    sub=util.sub;normal=util.lognormal
    key='population_group' if species else 'sequence_id'
    gut={r[key] for r in samples if r['species_label']=='guttatus'}
    til={r[key] for r in samples if r['species_label'] in ['TILI','MINOR','CAESPITOSA']}
    for name,ids,median,sd in [('complexSplitAge',gut|til,.674,.5),('tilingiiComplexAge',til,.382,.35)]:
        cal=sub(prior,'distribution',id=name,spec='beast.base.evolution.tree.MRCAPrior',tree='@'+treeid,monophyletic='true')
        ts=sub(cal,'taxonset',id=name+'.taxa',spec='TaxonSet')
        for sid in sorted(ids):sub(ts,'taxon',idref=sid)
        normal(cal,median,sd)
        # StarBEAST tutorial namespaces do not resolve this BEAST.base class.
        cal.find('distr').set('spec','beast.base.inference.distribution.LogNormalDistributionModel')
        for parameter in cal.find('distr').iter('parameter'):
            if parameter.get('spec') == 'RealParameter':
                parameter.set('spec','beast.base.inference.parameter.RealParameter')
        sub(trace,'log',idref=name)
    # MRCA loggers have no age density, so these do not add age calibrations.
    for label,ids in [('guttatusAge',gut)]+[(side+'Age',{r[key] for r in samples if r['broad_clade']==side}) for side in ['northern','coastal','southern']]:
        if len(ids)<2:continue
        cal=sub(prior,'distribution',id=label,spec='beast.base.evolution.tree.MRCAPrior',tree='@'+treeid,monophyletic='false')
        ts=sub(cal,'taxonset',id=label+'.taxa',spec='TaxonSet')
        for sid in sorted(ids):sub(ts,'taxon',idref=sid)
        sub(trace,'log',idref=label)

def build_models():
    samples=rows(ROOT/'design/samples.tsv');seqs={r.id:str(r.seq).upper() for r in SeqIO.parse(ROOT/'concatenated_full_CDS.fa','fasta')}
    assert set(seqs)=={r['sequence_id'] for r in samples}
    util=load(ROOT/'software/720_build_full_CDS_beast.py','xml_util');sub=util.sub;fixed=util.fixed;normal=util.lognormal
    tree=Phylo.read(ROOT/'design/fixed_individual_topology.nwk','newick');newick=dated_initial(tree,samples)
    beast=E.Element('beast',{'version':'2.7','namespace':util.NS})
    for sid in seqs:sub(beast,'taxon',id=sid,spec='Taxon')
    data=sub(beast,'data',id='alignment',spec='Alignment',dataType='nucleotide')
    for sid,seq in seqs.items():sub(data,'sequence',id='seq_'+sid,taxon=sid,totalcount=4,value=seq)
    sub(beast,'data',id='pos12',spec='FilteredAlignment',data='@alignment',filter='1::3,2::3')
    sub(beast,'data',id='pos3',spec='FilteredAlignment',data='@alignment',filter='3::3')
    sub(beast,'taxonset',id='taxa',spec='TaxonSet',alignment='@alignment')
    run=sub(beast,'run',id='mcmc',spec='MCMC',chainLength=1000000,storeEvery=1000)
    state=sub(run,'state',storeEvery=1000)
    sub(state,'tree',id='tree',name='stateNode',spec='Tree',taxonset='@taxa')
    values={'clock':.015,'clockSD':.2,'birth':10,'pos12rate':.3,'kappa12':2,'kappa3':2,'alpha12':.5,'alpha3':.5}
    for name,v in values.items():sub(state,'parameter',id=name,name='stateNode',spec='RealParameter',value=v,lower=0)
    sub(state,'parameter',id='rateCategories',name='stateNode',spec='IntegerParameter',dimension=2*len(seqs)-2,value=1,lower=0)
    sub(run,'init',id='start',spec='TreeParser',initial='@tree',taxa='@alignment',IsLabelledNewick='true',adjustTipHeights='false',newick=newick)
    clock=sub(beast,'branchRateModel',id='relaxedClock',spec='UCRelaxedClockModel',tree='@tree');clock.set('clock.rate','@clock')
    distr=sub(clock,'distr',spec='LogNormalDistributionModel',meanInRealSpace='true');fixed(distr,'M',1);sub(distr,'parameter',idref='clockSD',name='S');sub(clock,'rateCategories',idref='rateCategories')
    post=sub(run,'distribution',id='posterior',spec='CompoundDistribution');prior=sub(post,'distribution',id='prior',spec='CompoundDistribution')
    sub(prior,'distribution',id='treePrior',spec='YuleModel',tree='@tree',birthDiffRate='@birth')
    for name,median,sd in [('clock',.015,1),('birth',10,1.5),('pos12rate',.3,1),('kappa12',2,1.25),('kappa3',2,1.25)]:
        pp=sub(prior,'distribution',id=name+'Prior',spec='Prior',x='@'+name);normal(pp,median,sd)
    for name,mean in [('clockSD',.3333),('alpha12',1),('alpha3',1)]:
        pp=sub(prior,'distribution',id=name+'Prior',spec='Prior',x='@'+name);dd=sub(pp,'distr',spec='Exponential');fixed(dd,'mean',mean)
    like=sub(post,'distribution',id='likelihood',spec='CompoundDistribution',useThreads='false')
    for suffix,partition in [('12','pos12'),('3','pos3')]:
        ll=sub(like,'distribution',id='likelihood'+suffix,spec='ThreadedTreeLikelihood',data='@'+partition,tree='@tree',branchRateModel='@relaxedClock',useAmbiguities='true')
        site=sub(ll,'siteModel',spec='SiteModel',gammaCategoryCount=4,shape='@alpha'+suffix)
        if suffix=='12':site.set('mutationRate','@pos12rate')
        h=sub(site,'substModel',spec='HKY',kappa='@kappa'+suffix);sub(h,'frequencies',spec='Frequencies',data='@'+partition,estimate='true')
    for name in values:sub(run,'operator',id=name+'Scale',spec='ScaleOperator',parameter='@'+name,scaleFactor=.75,weight=3)
    # These proposals change heights or rates only. No topology proposal is included.
    for spec,attrs in [('ScaleOperator',dict(tree='@tree',scaleFactor=.9,weight=3)),('ScaleOperator',dict(tree='@tree',rootOnly='true',scaleFactor=.8,weight=3)),('beast.base.evolution.operator.Uniform',dict(tree='@tree',weight=30)),('UniformOperator',dict(parameter='@rateCategories',weight=20))]:sub(run,'operator',spec=spec,**attrs)
    up=sub(run,'operator',spec='UpDownOperator',scaleFactor=.9,weight=5);sub(up,'up',idref='clock');sub(up,'down',idref='tree')
    trace=sub(run,'logger',id='trace',fileName='posterior.log',logEvery=100,model='@posterior')
    for name in ['posterior','likelihood','prior',*values]:sub(trace,'log',idref=name)
    sub(trace,'log',id='rootHeight',spec='TreeHeightLogger',tree='@tree')
    add_calibrations(prior,trace,'tree',samples,util)
    trees=sub(run,'logger',id='trees',fileName='posterior.trees',mode='tree',logEvery=1000);sub(trees,'log',spec='beast.base.evolution.TreeWithMetaDataLogger',tree='@tree',branchratemodel='@relaxedClock',dp=10)
    screen=sub(run,'logger',id='screen',logEvery=1000)
    for name in ['posterior','likelihood','rootHeight']:sub(screen,'log',idref=name)
    validate_xml(beast,'BEAST2')
    E.ElementTree(beast).write(ROOT/'BEAST2/model.xml',encoding='utf-8',xml_declaration=True)
    write(ROOT/'BEAST2/settings.json',dict(engine='BEAST2',interpretation='Fixed-topology concatenated gene-sequence MRCA dates; not an MSC population-split estimate',gene_count=500,fixed_topology=True,partitions='HKY+Gamma4 positions1+2 versus3',clock_rate_reference='0.015/site/Ma on third-codon partition; logSD1',node_age_calibration_count=2,calibrations_independent=False,calibrated_root_includes_Porch=False))
    engines=['BEAST2']
    if (ROOT/'design/fixed_species_topology.nwk').exists():
        builder=load(ROOT/'software/848_prepare_starbeast500.py','msc_builder');builder.SOURCE=ROOT;builder.ROOT=ROOT
        # Imported archived helpers derive BASE from their staged __file__.
        # Bind the actual shared author template rather than a nested path.
        builder.TEMPLATE=SOFT/'canid_relaxed_clock_estimated.xml'
        assert builder.TEMPLATE.is_file(),builder.TEMPLATE
        genes=rows(ROOT/'design/retained_genes.tsv')
        builder.build(ROOT/'StarBEAST3/model.xml',genes,samples,outgroups=['TILINGII','MINOR','CAESPITOSA','PORCH'],root_age_prior=None)
        m=E.parse(ROOT/'StarBEAST3/model.xml');rr=m.getroot()
        rr.set('namespace',rr.get('namespace','')+':'+util.NS)
        ids={x.get('id'):x for x in rr.iter() if x.get('id')}
        # Porch is the only external root. Do not enforce all4 outgroups as a clade.
        prior=ids['prior'];prior.remove(ids['outgroupMonophyly'])
        init=ids['SBI'];init.set('method','fixed')
        newick=dated_initial(Phylo.read(ROOT/'design/fixed_species_topology.nwk','newick'),samples,True)
        sub(init,'fixed',estimate='false',id='FixedSpeciesStart',initial='@Tree.t:Species',IsLabelledNewick='true',adjustTipHeights='false',spec='beast.base.evolution.tree.TreeParser',newick=newick)
        disabled=[]
        for x in rr.iter('operator'):
            spec=x.get('spec','');target=x.get('tree','')+x.get('speciesTree','')
            if 'Species' in target and any(k in spec for k in ['NodeReheight','SubtreeSlide','WilsonBalding','Exchange']):x.set('weight','0.0');disabled.append(x.get('id'))
            if x.get('id')=='AdaptableTopologyOperator.tree.Species':x.set('weight','0.0');disabled.append(x.get('id'))
        add_calibrations(prior,ids['tracelog'],'Tree.t:Species',samples,util,True)
        ids['tracelog'].set('logEvery','100')
        validate_xml(rr,'StarBEAST3');m.write(ROOT/'StarBEAST3/model.xml',encoding='utf-8',xml_declaration=True)
        write(ROOT/'StarBEAST3/settings.json',dict(engine='StarBEAST3',interpretation='Fixed species-topology MSC population-divergence times, assuming no migration',genes=500,gene_tree_topologies_free=True,disabled_species_topology_operators=disabled,calibration_count=2,calibrated_root_includes_Porch=False))
        engines.append('StarBEAST3')
    write(ROOT/'design/dating_engines.json',engines)
    j=submit('dating_benchmark','benchmark',array='1-'+str(len(engines)),cpus=32,mem=128,hours=2,modules='module load GCC/12.2.0 Java/17',diagnostic=True)
    k=submit('choose_and_launch_dating','choose_engine',dep=j,mem=32,diagnostic=True)
    write(ROOT/'design/benchmark_submission.json',dict(benchmark=j,automatic_engine_choice=k,actual_genes=500,max_seconds_per_engine=3600,engines=engines))
    status('fixed_topology_dating_benchmarks_submitted',jobs=dict(benchmark=j,choose_and_launch=k),engines=engines)

def validate_xml(root, engine):
    ids=[x.get('id') for x in root.iter() if x.get('id')];assert len(ids)==len(set(ids)),Counter(ids)
    known=set(ids)
    for x in root.iter():
        for k,v in x.attrib.items():
            if k=='idref':assert v in known,(engine,x.attrib)
            if v.startswith('@'):assert v[1:] in known,(engine,x.attrib)
    assert {'complexSplitAge','tilingiiComplexAge'}<=known
    for name in ['complexSplitAge','tilingiiComplexAge']:
        node=next(x for x in root.iter() if x.get('id')==name);taxa={x.get('idref') for x in node.iter('taxon')}
        assert 'Porch' not in taxa and 'PORCH' not in taxa
        assert node.find('distr') is not None
    write(ROOT/engine/'XML_static_validation.json',dict(unique_ids=True,references_resolved=True,soft_calibration_nodes_present=2,Porch_excluded_from_both_calibrations=True,fixed_topology=True))

def java():
    heap=int(os.environ.get('CH4_BEAST_HEAP_GB','96'))
    return ['java',f'-Xmx{heap}g','-Djava.awt.headless=true','-Dbeast.user.package.dir='+str(SOFT/'beast_packages'),'-cp',str(SOFT/'launcher_2.7.8.jar')+':'+str(SOFT/'javafx17/*')+':'+str(SOFT/'beast_packages/BEAST.base/lib/*')+':'+str(SOFT/'beast_packages/BEAST.app/lib/*'),'beastfx.app.beast.BeastMCMC']

def engine_run(engine, path, seconds, seed):
    path.mkdir(exist_ok=True)
    if not (path/'model.xml').exists():shutil.copy2(ROOT/engine/'model.xml',path/'model.xml')
    (path/'gene_trees').mkdir(exist_ok=True)
    helper=load(ROOT/'software/879_checkpoint_helper.py','checkpoint_helper')
    resume=helper.resume_prepare(path);start=time.time();timed=False;job=os.environ.get('SLURM_JOB_ID','local')
    command=java()+[resume,'-threads','32','-seed',str(seed),'model.xml']
    write(path/'running.json',dict(engine=engine,started_unix=start,seconds_budget=seconds,command=command))
    with (path/f'engine_{job}.out').open('w') as out,(path/f'engine_{job}.err').open('w') as err:
        p=subprocess.Popen(command,cwd=path,stdout=out,stderr=err,start_new_session=True)
        try:rc=p.wait(timeout=seconds)
        except subprocess.TimeoutExpired:
            timed=True;os.killpg(p.pid,signal.SIGINT)
            try:rc=p.wait(timeout=45)
            except subprocess.TimeoutExpired:os.killpg(p.pid,signal.SIGKILL);rc=p.wait()
    report=helper.inspect(path);report.update(engine=engine,seconds=time.time()-start,returncode=rc,timed_out=timed,finite_output=report.get('finite_samples',0)>=2)
    # BeastMCMC may return zero after parser errors, so finite logs are essential.
    write(path/'progress.json',report);return report

def benchmark():
    engines=read(ROOT/'design/dating_engines.json');engine=engines[int(os.environ['SLURM_ARRAY_TASK_ID'])-1]
    report=engine_run(engine,ROOT/engine/'benchmark',3600,202610301)
    print(json.dumps(report),flush=True)

def read_trace(path):
    import pandas as pd
    df=pd.read_csv(path/'posterior.log',sep='\t',comment='#');df=df.apply(pd.to_numeric,errors='coerce').dropna()
    assert len(df)>1 and np.isfinite(df.to_numpy()).all();return df

def choose_engine():
    import arviz as az
    candidates=[]
    for engine in read(ROOT/'design/dating_engines.json'):
        report=read(ROOT/engine/'benchmark/progress.json')
        if not report.get('finite_output') or not report.get('checkpoint_exists'):continue
        df=read_trace(ROOT/engine/'benchmark');df=df.iloc[int(len(df)*.25):]
        keys=[k for k in df.columns if any(n in k for n in ['mrcatime(guttatusAge)','mrcatime(complexSplitAge)','mrcatime(tilingiiComplexAge)','mrca.age(guttatusAge)','mrca.age(complexSplitAge)','mrca.age(tilingiiComplexAge)'])]
        effective=[]
        if len(df)>=30:
            for k in keys:
                x=df[k].to_numpy()
                if np.std(x)>0:effective.append(float(az.ess(np.asarray(x)[None,:],method='bulk')))
        candidates.append(dict(engine=engine,valid=True,postburnin_samples=len(df),shared_age_columns=keys,minimum_age_ESS_per_hour=min(effective)*3600/report['seconds'] if effective else None,seconds=report['seconds'],last_state=report.get('last_sample')))
    write(ROOT/'results/engine_benchmark_comparison.json',candidates)
    if not candidates:status('dating_engine_initialization_needs_repair');raise RuntimeError('Neither engine produced valid checkpointed posterior samples')
    measurable=[r for r in candidates if r['minimum_age_ESS_per_hour'] is not None]
    if len(measurable)==len(candidates):winner=max(measurable,key=lambda r:r['minimum_age_ESS_per_hour']);reason='Higher minimum age-parameter ESS/hour in actual-data benchmark; preliminary efficiency, not convergence'
    else:
        winner=next((r for r in candidates if r['engine']=='BEAST2'),candidates[0]);reason='Insufficient comparable age ESS in short benchmark; use working concatenated fixed-topology BEAST2 for computational simplicity when available; report sequence-MRCA estimand'
    engine=winner['engine'];write(ROOT/'design/selected_dating_engine.json',dict(engine=engine,reason=reason,settings=read(ROOT/engine/'settings.json'),benchmarks=candidates))
    # Reuse selected benchmark as chain1; other2 chains use distinct seeds.
    for i in [1,2,3]:
        path=ROOT/engine/f'chain{i}'
        if i==1 and not path.exists():shutil.copytree(ROOT/engine/'benchmark',path)
        else:path.mkdir(exist_ok=True)
    j=submit('dating_round1','chain',array='1-3',cpus=32,mem=128,modules='module load GCC/12.2.0 Java/17',diagnostic=True)
    k=submit('dating_collect1','collect_dating',dep=j,mem=32,diagnostic=True)
    write(ROOT/'design/dating_submission.json',dict(engine=engine,three_chains=j,collector=k,round=1))
    status('fixed_topology_dating_sampling',engine=engine,jobs=dict(chains=j,collector=k),round=1,interpretation=read(ROOT/engine/'settings.json')['interpretation'])

def chain():
    engine=read(ROOT/'design/selected_dating_engine.json')['engine'];i=int(os.environ['SLURM_ARRAY_TASK_ID'])
    result=engine_run(engine,ROOT/engine/f'chain{i}',int(os.environ.get('CH4_BEAST_SECONDS','82000')),202610300+i)
    assert result['finite_output'] and result.get('checkpoint_exists'),result
    if not result['timed_out'] and result['returncode']!=0:raise RuntimeError(result)
    print(json.dumps(result),flush=True)

def collect_dating():
    import arviz as az
    engine=read(ROOT/'design/selected_dating_engine.json')['engine'];paths=[ROOT/engine/f'chain{i}' for i in [1,2,3]]
    validate_logged_topologies(paths,engine)
    dfs=[read_trace(p) for p in paths];post=[d.iloc[int(len(d)*.25):] for d in dfs];n=min(map(len,post))
    assert n>=2
    # Scientific quantities plus all global parameters; per-gene nuisance diagnostics
    # remain available in the raw MSC traces, rather than pretending every gene mixes.
    keys=[k for k in post[0].columns if k not in ['Sample','sample','state'] and all(k in d for d in post)]
    arrays={k:np.stack([d[k].to_numpy()[-n:] for d in post]) for k in keys if np.std(np.stack([d[k].to_numpy()[-n:] for d in post]))>0}
    result=az.summary(az.from_dict(posterior=arrays),hdi_prob=.95);result.to_csv(ROOT/'results/posterior_parameter_summary.csv',index_label='parameter')
    # For MSC, require all logged variables, retaining the previous strict policy.
    passed=bool(len(result)>0 and (result.ess_bulk>=200).all() and (result.ess_tail>=200).all() and (result.r_hat<=1.01).all())
    report=dict(engine=engine,converged=passed,postburnin_samples_per_chain=n,last_states=[int(d.iloc[-1,0]) for d in dfs],minimum_ESS_bulk=float(result.ess_bulk.min()),maximum_Rhat=float(result.r_hat.max()),burnin_fraction=.25,requirements='ESS bulk/tail >=200 and Rhat<=1.01 across all nonconstant logged variables; topology invariance verified separately',interpretation=read(ROOT/engine/'settings.json')['interpretation'])
    write(ROOT/'results/convergence.json',report)
    if not passed:
        previous=read(ROOT/'design/dating_submission.json');rnd=previous['round']+1
        j=submit('dating_round'+str(rnd),'chain',array='1-3',cpus=32,mem=128,modules='module load GCC/12.2.0 Java/17',diagnostic=True)
        k=submit('dating_collect'+str(rnd),'collect_dating',dep=j,mem=32,diagnostic=True)
        write(ROOT/'design/dating_submission.json',dict(engine=engine,three_chains=j,collector=k,round=rnd))
        status('fixed_topology_dating_sampling',engine=engine,round=rnd,convergence=report,jobs=dict(chains=j,collector=k));return
    write(ROOT/'results/final_summary_ready.json',dict(convergence=report,posterior_table=str(ROOT/'results/posterior_parameter_summary.csv'),gene_data=read(ROOT/'results/final_gene_counts.json'),topology=read(ROOT/'results/topology_decision.json'),chronogram_status='Posterior trees available; combined MCC pending'))
    combine_trees(paths,engine)

def validate_logged_topologies(paths,engine):
    expected=Phylo.read(ROOT/'design'/('fixed_individual_topology.nwk' if engine=='BEAST2' else 'fixed_species_topology.nwk'),'newick')
    target=clades(expected);checks=[]
    for path in paths:
        header=[];first=None;last=None
        for line in (path/'posterior.trees').open():
            if re.match(r'\s*tree STATE_',line):
                if line.rstrip().endswith(';'):
                    if first is None:first=line
                    last=line
            elif first is None:header.append(line)
        assert first and last,('No complete posterior trees',path)
        for name,line in [('first',first),('last',last)]:
            observed=Phylo.read(io.StringIO(''.join(header)+line+'\nEnd;\n'),'nexus')
            assert clades(observed)==target,('Fixed topology changed',path,name)
        checks.append(dict(chain=path.name,first_and_last_logged_topology_match=True))
    write(ROOT/'results/topology_invariance_checks.json',dict(engine=engine,checks=checks))

def combine_trees(paths,engine):
    header=None;trees=[]
    for path in paths:
        pre=[];tt=[]
        for line in (path/'posterior.trees').open():
            if re.match(r'\s*tree STATE_',line):
                if line.rstrip().endswith(';'):tt.append(line)
            elif not tt:pre.append(line)
        if header is None:header=pre
        else:assert pre==header,'Different translation tables; do not combine'
        trees.extend(tt[int(len(tt)*.25):])
    dest=ROOT/'results/combined_posterior.trees'
    with dest.open('w') as f:
        f.writelines(header)
        for i,line in enumerate(trees):f.write(re.sub(r'tree STATE_[0-9]+',f'tree STATE_{i}',line,count=1))
        f.write('End;\n')
    j=submit('annotate_final_tree','annotate',cpus=2,mem=64,modules='module load GCC/12.2.0 Java/17',diagnostic=True)
    status('dating_converged_tree_annotation_submitted',engine=engine,annotation_job=j)

def annotate():
    cmd=java();cmd[-1]='beastfx.app.treeannotator.TreeAnnotator';cmd+=['-burnin','0','-heights','ca',str(ROOT/'results/combined_posterior.trees'),str(ROOT/'results/fixed_topology_dated_MCC.tree')]
    with (ROOT/'logs/treeannotator.out').open('w') as out,(ROOT/'logs/treeannotator.err').open('w') as err:subprocess.run(cmd,stdout=out,stderr=err,check=True)
    assert (ROOT/'results/fixed_topology_dated_MCC.tree').stat().st_size>100
    report=read(ROOT/'results/final_summary_ready.json');report['chronogram_status']='MCC tree complete';write(ROOT/'results/final_summary_ready.json',report)
    status('dating_complete',engine=report['convergence']['engine'],results_final=True)

if __name__=='__main__':
    stopped()
    globals()[sys.argv[1]]()
