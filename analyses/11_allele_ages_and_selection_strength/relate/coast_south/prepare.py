from pathlib import Path
import collections,json,sys,time
import numpy as np
from cyvcf2 import VCF
sys.path.insert(0,str(Path(__file__).resolve().parent))
import helpers as H
E=H.EXT;B=H.B
GROUPS={'coast':{'anc':'coast_anc_node997','der':'coast_der_node1057'},'south':{'anc':'south_anc_node1145_noSCH','der':'south_der_node1194'}}
def main():
 registry=H.read(B/'selection_scans/diploshic_active_group_results_20261110.json');chroms=H.read(B/'selection_scans/relate_north_current_windows_20261107/design/chromosomes.json');H.write(E/'design/frozen_active_registry.json',registry)
 tools=[B/'argscape_test_chr1/tools/beagle.29Oct24.c8e.jar',B/'tools/relate/relate_v1.2.4_x86_64_static/bin/Relate',B/'tools/relate/relate_v1.2.4_x86_64_static/scripts/EstimatePopulationSize/EstimatePopulationSize.sh',B/'tools/relate/relate_v1.2.4_x86_64_static/scripts/SampleBranchLengths/SampleBranchLengths.sh',B/'tools/iSAFE_candidate_localization/isafe/isafeclass.py',B/'scripts/20261106_resource_autorecovery.py']
 hashes={str(p):H.digest(p) for p in list((E/'software').glob('*.py'))+list((E/'software').glob('*.R'))+list((E/'software').glob('*.sh'))+tools}
 for pair,groups in GROUPS.items():
  root=E/pair
  if (root/'design/source_hashes.json').exists():continue
  for d in ['design','inputs','initial','coalescence','markers','ages','mappings','runs','results','figures','logs','jobs']:(root/d).mkdir(parents=True,exist_ok=True)
  
  if not (root/'software').exists():(root/'software').symlink_to(E/'software',target_is_directory=True)
  samples={};windows=[];sources={};inputpaths=[]
  for target,gid in groups.items():
   samples[target]=(B/f'selection_scans/six_focal_groups/samples/{gid}.samples.txt').read_text().split();profile=H.read(B/f'selection_scans/diploshic_native_groups_20261030/profiles/{gid}.json');assert set(profile['sample_names'])==set(samples[target]);assert len(samples[target])==len(set(samples[target]))
   production=Path(registry['groups'][gid]['root']);pred=production/'results/empirical_predictions.tsv';assert registry['groups'][gid]['state']=='complete' and (production/'results/completion.json').exists();sources[target]=dict(group=gid,production=str(production),prediction_source=str(pred),prediction_SHA256=H.digest(pred),completion_SHA256=H.digest(production/'results/completion.json'))
   inputpaths += [pred,production/'results/completion.json',B/f'selection_scans/six_focal_groups/samples/{gid}.samples.txt']
   for r in H.rows(pred):
    if r['predicted_class'] not in ['hard','soft']:continue
    x=dict(task_id=len(windows)+1,target=target,group=gid,chrom=r['chrom'],start0=int(r['target_start0']),end0=int(r['target_end0']),context_start0=int(r['context_start0']),context_end0=int(r['context_end0']),diploshic_class=r['predicted_class'],diploshic_winning_score=float(r['winning_score']),diploshic_selection_score=float(r['central_sweep_score']),prob_hard=float(r['prob_hard']),prob_soft=float(r['prob_soft']),min_callable_fraction=float(r['min_callable_fraction']));assert x['end0']-x['start0']==50000 and x['context_end0']-x['context_start0']==550000;windows.append(x)
  assert len(samples['anc'])==23 and len(samples['der'])=={'coast':17,'south':22}[pair] and not set(samples['anc'])&set(samples['der'])
  cc=[{k:q[k] for k in ['chrom','chrom_len','vcf','mask_fasta']} for q in chroms];assert [q['chrom'] for q in cc]==[f'Chr_{i:02d}' for i in range(1,15)]
  v=VCF(cc[0]['vcf']);assert set(sum(samples.values(),[]))<=set(v.samples);v.close()
  for q in cc:
   ch=q['chrom'];p=Path(q['vcf']);inputpaths.extend([p,next(i for i in [Path(str(p)+'.tbi'),Path(str(p)+'.csi')] if i.exists()),B/f'smcpp_runs/smcpp_six_focal_variant_mask/mask/by_chr/six_focal.{ch}.snpable_plus_failed_variants.mask.bed.gz',B/f'genetic_load_six_focal/sift4g_six_focal_uniref100/outgroup/Porch.{ch}.allSites.vcf.gz'])
  identity=[]
  for p in inputpaths:
   s=p.stat();identity.append(dict(path=str(p),bytes=s.st_size,mtime_ns=s.st_mtime_ns))
  c=dict(authority='User requested remaining pairs using exact current pooled North approach',pair=pair,groups=samples,group_ids=groups,candidates=len(windows),target_candidate_counts=dict(collections.Counter(w['target'] for w in windows)),mu=1.5e-8,generation_years=1,recombination_rate=4e-8,initial_haploid_N=None,initial_N_scope='Own-pair FSC NROOT haploid copies, no doubling, scalar initialization only',coalescence_iterations=10,coalescence_bins='2,8,0.2',phase='Pair-only Beagle5.4 with4cM/Mb; original called genotypes preserved; no reused131-sample1cM/Mb phase',ancestral_proxy='Homozygous Porch base matching REF/ALT; no Porch ingroup tips',ancestral_callability='Homozygous Porch availability applied at all callable bases',callability='Existing SNPable+failedvariant mask, unique simple SNVs, at least50% fully called diploids each group, original calls restored/parity checked',markers=['native_default_top1_iSAFE','maximum_Hudson_FST_sensitivity'],iSAFE_eligibility='Exact North adaptive donor;>=1000segregating SNPs and>=200kb span;central50kb,nativefreq<.95,present in original focal calls',marker_scope='Linked candidates,not confirmed causal;polarized derived mutation dated regardless focal enrichment',branch_samples=200,burnin=100,thin=2,retained_draws=50,within_branch_uniform_draws=100,sampling_convergence_established=False,seed={'coast':2026111011,'south':2026111012}[pair],concurrency_cap=None,original_North_source=str(E/'software/north_source_reference.py'),classifier_sources=sources,no_two_population_Relate=True,no_external_migration_or_size_epoch_input=True,CI_policy='Actual own-pair FSC and moments100-bootstrap CIs only;point init does not wait CIs',support_cutoffs=[0,.5,.6,.7,.8,.9,.95,.99])
  H.write(root/'design/contract.json',c);H.write(root/'design/windows.json',windows);H.table(root/'design/windows.tsv',windows);H.write(root/'design/chromosomes.json',cc);H.write(root/'design/input_identity.json',identity)
  hashes_pair=dict(hashes);hashes_pair.update({str(root/'design'/n):H.digest(root/'design'/n) for n in ['contract.json','windows.json','chromosomes.json']});H.write(root/'design/source_hashes.json',hashes_pair)
  H.write(root/'results/preparation.json',dict(state='complete',windows=len(windows),groups={k:len(v) for k,v in samples.items()},haplotypes=2*sum(map(len,samples.values())),all14input_resources_present=True,raw_vcf_membership_verified=True,phase_compatibility='New pair-only phase required;existing131/default1cM/Mb preserved',source_hashes_frozen=True,time=time.time()))
  print(pair,json.dumps(H.read(root/'results/preparation.json')))
if __name__=='__main__':main()
