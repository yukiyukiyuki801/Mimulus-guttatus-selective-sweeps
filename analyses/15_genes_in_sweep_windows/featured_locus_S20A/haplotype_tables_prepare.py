"""Representative allele tags, conditional EHH and gene-body network inputs."""
from pathlib import Path
import csv,json,collections,hashlib,gzip,sys,time,math
import numpy as np
B=Path(__file__).resolve().parents[3];R=Path(__file__).resolve().parents[1]
ANN=Path('/gpfs/gibbs/project/coughlan/shared/genomes/ref/annotations/Mguttatusvar_IM62_797_v3.1.gene.gff3.gz')
PAIRS={'north':B/'selection_scans/relate_north_current_windows_20261107','coast':B/'selection_scans/relate_coast_south_extension_20261110/coast','south':B/'selection_scans/relate_coast_south_extension_20261110/south'}
SOURCE=B/'selection_scans/sweep_gene_functional_annotation_20261111/results/expanded_climate_candidates_background_context.tsv'
def rows(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,x):
 p.parent.mkdir(parents=True,exist_ok=True);q=p.with_name(p.name+'.tmp');q.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n');q.replace(p)
def table(p,a,keys=None):
 p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=keys or list(a[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(a)
def setup():
 for d in ['design','results','cases','logs']: (R/d).mkdir(exist_ok=True,parents=True)
 allrows=rows(SOURCE);bygene=collections.defaultdict(list)
 for q in allrows:bygene[q['gene_id']].append(q)
 keys=sorted(bygene,key=lambda g:(g!='Migut.02G169200',g));cases=[]
 for i,g in enumerate(keys,1):
  records=sorted(bygene[g],key=lambda q:(-float(q['combined_central_sweep_support']),q['group'],int(q['target_start0'])))
  focal=records[0];assert focal['status']=='der'
  cases.append(dict(id=i,gene_id=g,pair=focal['clade'],target=focal['status'],group=focal['group'],chrom=focal['chrom'],gene_start0=int(focal['gene_start0']),gene_end0=int(focal['gene_end0']),target_start0=int(focal['target_start0']),target_end0=int(focal['target_end0']),combined_support=float(focal['combined_central_sweep_support']),Arabidopsis_id=focal['Arabidopsis_id'],Arabidopsis_function=focal['Arabidopsis_function'],hypotheses=sorted({q['hypothesis'] for q in records}),all_candidate_group_records=records))
 assert len(cases)==20 and len(allrows)==32
 write(R/'design/cases.json',cases);write(R/'design/source_identity.json',dict(path=str(SOURCE),sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),annotation=str(ANN),annotation_sha256=hashlib.sha256(ANN.read_bytes()).hexdigest()))
 write(R/'design/contract.json',dict(scope='20 distinct function-informed candidate genes; no additional extreme percentile gate',primary_pair='Highest combined P(hard)+P(soft) among frozen derived-group gene records; deterministic group/window tie',core_rule='Prefer gene-body variants with >=80% complete original diploids per group and >=2 copies each core state in focal group; maximize focal-minus-paired allele frequency, then complete call rate and minor-count coverage; choose nucleotide enriched in focal group; not a causal assignment',fallback='If no eligible gene-body tag, retain original-call-quality gene SNP without balanced states; if no called-quality gene SNP search central 50kb and flag distance; missing remains missing',core_choice_independent_of_EHH=True,phase='Existing matched pair-only Beagle, original called dosage parity; no independently phased pairs merged',flanks_bp=500000,network='Gene body only, all phase haplotypes with original called diploid core; unique sequence nodes retain all tips/core states',network_site_QC='>=80% complete original diploids in both groups; phased missing flank calls flagged/imputed',EHH='sum_h n_h(n_h-1) / [n_core(n_core-1)] per core state, per group, both physical directions',EHH_marker_sets=['all_retained_pair_phase_sites','original_callrate80_both_groups'],uncertainty='No phasing confidence/posterior or empirical recombination map; physical distances only; no normalized iHS or significance claim',no_new_phasing=True,no_HPC_concurrency_cap=True))
 print('Prepared',len(cases),'genes',flush=True)
def load(case):
 p=PAIRS[case['pair']]/'inputs'/case['chrom'];meta=json.loads((p/'completion.json').read_text());assert meta['called_genotype_changes']==0
 with np.load(p/'original.npz') as z:orig={k:z[k] for k in ['positions','genotypes','REF','ALT','flip']}
 a=max(0,case['target_start0']-500000);b=case['target_end0']+500000;parts=[]
 for block in range(a//1000000,(b-1)//1000000+1):
  f=p/f'block_{block:03d}.npz'
  if f.exists():
   with np.load(f) as z:parts.append({k:z[k] for k in z.files})
 data={k:np.concatenate([part[k] for part in parts]) for k in parts[0]};keep=(data['positions']>=a)&(data['positions']<b);data={k:x[keep] for k,x in data.items()}
 index=np.searchsorted(orig['positions'],data['positions']);assert np.array_equal(orig['positions'][index],data['positions']);gt=orig['genotypes'][index];valid=(gt>=0).all(2)
 assert np.array_equal(orig['REF'][index],data['REF']) and np.array_equal(orig['ALT'][index],data['ALT']) and np.array_equal(orig['flip'][index],data['flip'])
 h=data['haplotypes'];unflipped=np.where(data['flip'][:,None],1-h,h);dos=unflipped.reshape(gt.shape).sum(2);assert np.array_equal(dos[valid],gt.sum(2)[valid])
 cfg=json.loads((PAIRS[case['pair']]/'design/contract.json').read_text());names=cfg['groups']['anc']+cfg['groups']['der'];assert names==meta['names'];na=len(cfg['groups']['anc']);assert gt.shape[1]==len(names)
 return p,meta,data,gt,valid,names,na
def annotations(case,positions):
 features=collections.defaultdict(set);wanted=set(map(int,positions))
 with gzip.open(ANN,'rt') as f:
  for line in f:
   if line.startswith('#'):continue
   a=line.rstrip().split('\t')
   if a[0]!=case['chrom'] or a[2] not in ['CDS','five_prime_UTR','three_prime_UTR','exon']:continue
   x,y=int(a[3])-1,int(a[4]);
   if y<=case['gene_start0'] or x>=case['gene_end0']:continue
   for p in wanted:
    if x<=p<y:features[p].add(a[2])
 return features
def candidate_variants(case,data,gt,valid,na):
 nA=2*valid[:,:na].sum(1);nD=2*valid[:,na:].sum(1);dose=np.where(valid[:,:,None],gt,0).sum(2);altA=dose[:,:na].sum(1);altD=dose[:,na:].sum(1)
 fA=np.divide(altA,nA,out=np.full(len(nA),np.nan),where=nA>0);fD=np.divide(altD,nD,out=np.full(len(nD),np.nan),where=nD>0);pA=np.where(data['flip'],1-fA,fA);pD=np.where(data['flip'],1-fD,fD)
 difference=pD-pA;state=np.where(difference>0,1,0);freqA=np.where(state==1,pA,1-pA);freqD=np.where(state==1,pD,1-pD);derived=np.where(data['flip'],data['REF'],data['ALT']);ancestral=np.where(data['flip'],data['ALT'],data['REF']);base=np.where(state==1,derived,ancestral)
 good=(nA>=.8*2*na)&(nD>=.8*2*(gt.shape[1]-na))&(np.abs(difference)>0)
 in_gene=(data['positions']>=case['gene_start0'])&(data['positions']<case['gene_end0']);in_win=(data['positions']>=case['target_start0'])&(data['positions']<case['target_end0']);minor=np.minimum(freqD*nD,(1-freqD)*nD);balanced=minor>=2-1e-8
 tiers=np.where(in_gene&good&balanced,0,np.where(in_gene&good,1,np.where(in_win&good&balanced,2,np.where(in_win&good,3,99))))
 idx=np.flatnonzero(tiers<99);features=annotations(case,data['positions'][idx]);center=(case['gene_start0']+case['gene_end0'])/2
 idx=sorted(idx,key=lambda i:(int(tiers[i]),-abs(float(difference[i])),-min(nA[i]/(2*na),nD[i]/(2*(gt.shape[1]-na))),-float(minor[i]),abs(float(data['positions'][i])-center),int(data['positions'][i])))
 out=[]
 for rank,i in enumerate(idx,1):
  position=int(data['positions'][i]);out.append(dict(case_id=case['id'],gene_id=case['gene_id'],pair=case['pair'],focal_group=case['group'],rank=rank,phase_index=int(i),chrom=case['chrom'],position1=position+1,REF=data['REF'][i],ALT=data['ALT'][i],ancestral_proxy=ancestral[i],derived_base=derived[i],enriched_base=base[i],enriched_polarized_state=int(state[i]),enriched_is_derived=bool(state[i]),frequency_anc=float(freqA[i]),frequency_der=float(freqD[i]),focal_enrichment=float(abs(difference[i])),original_called_anc=int(nA[i]),original_called_der=int(nD[i]),called_fraction_anc=float(nA[i]/(2*na)),called_fraction_der=float(nD[i]/(2*(gt.shape[1]-na))),focal_minor_allele_copies=int(round(minor[i])),selection_tier=int(tiers[i]),in_gene=bool(in_gene[i]),distance_outside_gene_bp=0 if in_gene[i] else min(abs(position-case['gene_start0']),abs(position-(case['gene_end0']-1))),feature_overlap=';'.join(sorted(features[position])) or ('gene_intron_or_unannotated_transcript_region' if in_gene[i] else 'outside_gene_tag'),not_confirmed_causal=True))
 return out
def ehh(data,tip_indices,core,positions_to_use,case,group,recipe,coremeta):
 h=data['haplotypes'];pos=data['positions'];out=[]
 for allele in [0,1]:
  tips=np.asarray([j for j in tip_indices if h[core,j]==allele]);n=len(tips);den=n*(n-1)
  base=dict(case_id=case['id'],gene_id=case['gene_id'],pair=case['pair'],group=group,marker_set=recipe,core_position1=int(pos[core])+1,core_polarized_state=allele,core_base=coremeta['derived_base'] if allele else coremeta['ancestral_proxy'],is_focal_enriched_state=allele==coremeta['enriched_polarized_state'],core_haplotypes=n)
  out.append(dict(base,position1=int(pos[core])+1,distance_bp=0,direction='core',EHH=1. if n>=2 else '',unique_extended_haplotypes=1 if n else 0,estimable=n>=2))
  if n<2:continue
  for direction,indices in [('left',[i for i in positions_to_use if i<core and pos[core]-pos[i]<=500000][::-1]),('right',[i for i in positions_to_use if i>core and pos[i]-pos[core]<=500000])]:
   labels=np.zeros(n,dtype=np.int64);zero=False
   for i in indices:
    if not zero:
     _,labels,counts=np.unique(labels*2+h[i,tips],return_inverse=True,return_counts=True);value=float(np.sum(counts*(counts-1))/den);unique=len(counts);zero=value==0
    else:value=0.;unique=n
    out.append(dict(base,position1=int(pos[i])+1,distance_bp=int(pos[i]-pos[core]),direction=direction,EHH=value,unique_extended_haplotypes=unique,estimable=True))
 return out
def process(i):
 case=json.loads((R/'design/cases.json').read_text())[i-1];out=R/'cases'/f'{i:03d}_{case["gene_id"]}';out.mkdir(exist_ok=True,parents=True)
 if (out/'completion.json').exists():return
 start=time.time();source,meta,data,gt,valid,names,na=load(case);candidates=candidate_variants(case,data,gt,valid,na)
 table(out/'candidate_core_rankings.tsv',candidates,keys=list(candidates[0]) if candidates else ['case_id','gene_id','rank','position1'])
 if not candidates:write(out/'completion.json',dict(state='complete_missing_core',case=case,reason='No positive-enrichment variant with balanced original call availability in gene or central window',seconds=time.time()-start));return
 coremeta=candidates[0];core=int(coremeta['phase_index']);corepos=int(data['positions'][core]);corevalid=valid[core];tip_indices=np.repeat(corevalid,2).nonzero()[0];nc=len(names)
 np.savez_compressed(out/'region_phase.npz',**data,original_genotypes=gt,original_complete_diploid=valid,sample_names=np.asarray(names),core_index=core,core_called_tips=tip_indices)
 corecalls=[];tips=[]
 for j,name in enumerate(names):
  g=gt[core,j];group='anc' if j<na else 'der';called=bool(corevalid[j]);unphased='/'.join(data['REF'][core] if x==0 else data['ALT'][core] if x==1 else '.' for x in g)
  corecalls.append(dict(case_id=i,gene_id=case['gene_id'],pair=case['pair'],sample=name,group=group,chrom=case['chrom'],position1=corepos+1,REF=data['REF'][core],ALT=data['ALT'][core],enriched_base=coremeta['enriched_base'],original_GT=unphased,original_complete=called,enriched_allele_count=(sum((data['REF'][core] if x==0 else data['ALT'][core])==coremeta['enriched_base'] for x in g) if called else ''),diploid_called_alleles=2 if called else 0))
  for copy in range(2):
   tip=2*j+copy;tips.append(dict(case_id=i,gene_id=case['gene_id'],tip_id=f'h{tip+1:03d}',sample=name,haplotype_copy=copy+1,group=group,pair=case['pair'],core_original_complete=called,included_network_and_EHH=called,core_polarized_state=int(data['haplotypes'][core,tip]),core_base=coremeta['derived_base'] if data['haplotypes'][core,tip] else coremeta['ancestral_proxy'],is_focal_enriched_state=int(data['haplotypes'][core,tip])==coremeta['enriched_polarized_state']))
 table(out/'core_original_genotypes.tsv',corecalls);table(out/'haplotype_tip_metadata.tsv',tips)
 countA=valid[:,:na].mean(1);countD=valid[:,na:].mean(1);qc=(countA>=.8)&(countD>=.8);qc[core]=True
 tracks=[]
 for recipe,use in [('all_retained_pair_phase_sites',np.arange(len(data['positions']))),('original_callrate80_both_groups',np.flatnonzero(qc))]:
  for group,indices in [('anc',[j for j in tip_indices if j<2*na]),('der',[j for j in tip_indices if j>=2*na])]:tracks+=ehh(data,indices,core,use,case,group,recipe,coremeta)
 table(out/'EHH_decay.tsv',tracks)
 gene_mask=(data['positions']>=case['gene_start0'])&(data['positions']<case['gene_end0'])&qc
 # Include all retained sites, then remove monomorphic sites among included tips.
 selected=np.flatnonzero(gene_mask);h=data['haplotypes'][selected][:,tip_indices];poly=(h.min(1)!=h.max(1)) if len(selected) else np.zeros(0,bool);selected=selected[poly];h=h[poly]
 ancestral=np.where(data['flip'][selected],data['ALT'][selected],data['REF'][selected]);derived=np.where(data['flip'][selected],data['REF'][selected],data['ALT'][selected]);dna=np.where(h,derived[:,None],ancestral[:,None]);seqs=[''.join(dna[:,j]) for j in range(len(tip_indices))];nodeids={};network=[]
 with (out/'gene_haplotypes.fasta').open('w') as f:
  for tip,seq in zip(tip_indices,seqs):
   name=f'h{tip+1:03d}';f.write('>'+name+'\n'+seq+'\n');nodeids.setdefault(seq,'node_'+str(len(nodeids)+1))
   rec=dict(tips[int(tip)]);rec.update(node_id=nodeids[seq],gene_haplotype_sequence=seq);network.append(rec)
 table(out/'network_haplotype_assignments.tsv',network)
 variantrows=[dict(chrom=case['chrom'],position1=int(data['positions'][j])+1,REF=data['REF'][j],ALT=data['ALT'][j],ancestral_proxy=ancestral[k],derived_base=derived[k],original_call_fraction_anc=float(countA[j]),original_call_fraction_der=float(countD[j])) for k,j in enumerate(selected)]
 table(out/'network_variable_positions.tsv',variantrows,keys=list(variantrows[0]) if variantrows else ['chrom','position1','REF','ALT','ancestral_proxy','derived_base','original_call_fraction_anc','original_call_fraction_der'])
 # Metadata includes imputed-flank exposure rather than treating imputation as observation.
 missing=1-valid.mean(1);write(out/'completion.json',dict(state='complete',case=case,core=coremeta,candidate_core_variants=len(candidates),region_SNPs=len(data['positions']),region_first_position1=int(data['positions'][0])+1,region_last_position1=int(data['positions'][-1])+1,original_core_called_diploids=int(corevalid.sum()),excluded_missing_core_diploids=int((~corevalid).sum()),included_core_called_haplotypes=len(tip_indices),network_gene_variable_SNPs=len(selected),network_unique_haplotypes=len(nodeids),network_all_tip_haplotypes=len(network),EHH_table_rows=len(tracks),phase_missing_flank_diploid_fraction_mean=float(missing.mean()),phase_missing_flank_diploid_fraction_max=float(missing.max()),phase_only_pair_sites_source=str(source),called_dosage_parity_passed=True,no_phase_confidence_available=True,no_paralog_depth_claimed=True,phase_imputation_versus_observed_flagged=True,seconds=time.time()-start))
 print(case['gene_id'],coremeta['position1'],coremeta['enriched_base'],'delta',coremeta['focal_enrichment'],'network',len(nodeids),'secs',round(time.time()-start,1),flush=True)
def finalize():
 cases=json.loads((R/'design/cases.json').read_text());complete=[];cores=[];ehh=[];tips=[];gt=[]
 for case in cases:
  p=R/'cases'/f'{case["id"]:03d}_{case["gene_id"]}';q=json.loads((p/'completion.json').read_text());complete.append(q)
  if q['state']=='complete':
   cores.append(q['core']);tips+=rows(p/'haplotype_tip_metadata.tsv');gt+=rows(p/'core_original_genotypes.tsv')
 table(R/'results/primary_core_variants.tsv',cores);table(R/'results/all_core_original_genotypes.tsv',gt);table(R/'results/all_haplotype_tip_metadata.tsv',tips)
 write(R/'results/completion.json',dict(state='complete',gene_cases=len(cases),complete_cores=len(cores),missing_cores=sum(q['state']!='complete' for q in complete),cases=complete))
 print('Completed',len(cases),'gene cases')
if __name__=='__main__':
 mode=sys.argv[1]
 if mode=='setup':setup()
 elif mode=='case':process(int(sys.argv[2]))
 elif mode=='finalize':finalize()
