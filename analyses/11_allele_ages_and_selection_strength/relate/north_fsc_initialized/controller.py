from pathlib import Path
import collections,csv,fcntl,gzip,hashlib,json,os,re,shutil,subprocess,sys,time
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import resource_helpers as H
R=H.ROOT;B=H.B
FSC=B/'fsc_north_corrected_fourfold_20261107'
OLD=B/'selection_scans/relate_north_current_windows_20261107'
RELATE=B/'tools/relate/relate_v1.2.4_x86_64_static'
def configuration():
    c=H.read(R/'design/contract.json')
    if (R/'inputs/fsc_choice.json').exists():c['initial_haploid_N']=H.read(R/'inputs/fsc_choice.json')['initial_haploid_N']
    return c
def legacy():
    m=H.module('frozen_native_relate_controller',R/'software/legacy_workflow.py')
    #The byte-identical legacy file moved from scripts/ to branch/software/.
    #Rebind workspace/tool paths as well as the branch output and config.
    m.B=B;m.ROOT=R;m.PY=H.PY;m.RELATE=RELATE;m.cfg=configuration
    assert (m.RELATE/'bin/Relate').is_file(),m.RELATE
    return m
def input_check(chrom=None):
    for x in H.read(R/'inputs/native_input_bindings.json'):
        p=Path(x['path'])
        if chrom and p.parent.name!=chrom:continue
        assert p.stat().st_size==x['bytes'] and p.stat().st_mtime_ns==x['mtime_ns'],('Frozen Relate input changed',p)
    choice=R/'inputs/fsc_choice.json';binding=R/'design/fsc_choice_binding.json'
    if choice.exists():assert H.digest(choice)==H.read(binding)['sha256'],'FSC Ne choice changed'
def bind_fsc():
    if (R/'inputs/fsc_choice.json').exists():input_check();return True
    ready=FSC/'results/original_fit_completion.json'
    if not ready.exists():return False
    f=H.read(ready);model=f['working_AIC_winner'];p=FSC/'results/models'/model/'best_joint_MLE.json';point=H.read(p);summary=f['models'][model]['summary']
    n=float(point['NROOT']);assert np.isfinite(n) and n>0 and point['TSPLIT']>0
    value=dict(model=model,initial_haploid_N=n,root_diploid_Ne=n/2,split_generations=float(point['TSPLIT']),conversion='FSC NROOT already counts haploid gene copies; no extra doubling. Corresponds to replacing the former mean moments root diploid Ne.',source=str(p),source_sha256=H.digest(p),selection_source=str(ready),selection_sha256=H.digest(ready),selection_summary=summary,all_FSC_parameters_archived=point,parameters_actually_passed_to_Relate=['NROOT_as_scalar_initial_N'],time=time.time())
    H.write(R/'inputs/fsc_choice.json',value);H.write(R/'design/fsc_choice_binding.json',dict(sha256=H.digest(R/'inputs/fsc_choice.json'),source_sha256=value['source_sha256']))
    docs('FSC original-data model selection complete; pooled Relate rerun released')
    return True
def initial(i):
    input_check(f'Chr_{i:02d}');m=legacy();m.initial(i)
    H.write(H.directory('initial',i)/'completion.json',dict(state='complete',chrom=i,initial_haploid_N=configuration()['initial_haploid_N'],native_completion=H.read(R/f'initial/complete_{i}.json')))
def coalescence(_):
    input_check();m=legacy();m.coalescence()
    H.write(H.directory('coalescence',1)/'completion.json',H.read(R/'coalescence/completion.json'))
def open_text(p):return gzip.open(p,'rt') if str(p).endswith('.gz') else Path(p).open()
def mapping(i):
    chrom=f'Chr_{i:02d}';want={c['position1']:c for c in H.cases() if c['chrom']==chrom};result={};p=R/f'coalescence/north_chr{i}.mut'
    if not p.exists():p=Path(str(p)+'.gz')
    with open_text(p) as f:
        for q in csv.DictReader(f,delimiter=';'):
            pos=int(q['pos_of_snp'])
            if pos in want:result[str(pos)]=q
    H.write(R/'mappings'/f'{chrom}.json',result)
    H.write(H.directory('mapping',i)/'completion.json',dict(state='complete',chrom=chrom,requested=len(want),found=len(result),sha256=H.digest(R/'mappings'/f'{chrom}.json')))
def age(i):
    c=H.case(i);cfg=configuration();m=legacy();d=H.directory('age',i);pos=c['position1'];ci=int(c['chrom'].split('_')[-1]);mapping=H.read(R/'mappings'/f'{c["chrom"]}.json').get(str(pos));rec=dict(case=c,mapping_usable=m.mapping_ok(mapping),age_reason='usable' if m.mapping_ok(mapping) else 'Missing/flipped/unmapped/multibranch; frozen marker not replaced')
    if not m.mapping_ok(mapping):H.write(d/'completion.json',rec);return
    assert mapping['ancestral_allele/alternative_allele'].strip().split('/')==[c['ancestral_base'],c['derived_base']],'Mutation orientation changed'
    seed=(cfg['seed']+ci*1000003+pos)%2147483646+1;prefix=d/f'sampled_{pos}'
    m.run(['bash',RELATE/'scripts/SampleBranchLengths/SampleBranchLengths.sh','-i',R/'coalescence'/f'north_chr{ci}','-o',prefix,'-m',str(cfg['mu']),'--coal',R/'coalescence/north.coal','--format','n','--num_samples',str(cfg['branch_samples']),'--first_bp',str(pos),'--last_bp',str(pos),'--seed',str(seed)],d,d/'sampling.log')
    site=[]
    with Path(str(prefix)+'.sites').open() as f:
        names=next(f).split()[1:];next(f)
        for line in f:
            a=line.split()
            if int(a[0])==pos:site=list(a[1])
    edited=names!=list(map(str,range(92))) or ''.join(site)!=c['expected_sites'];bounds=[]
    if not edited:
        with Path(str(prefix)+'.newick').open() as f:
            for j,line in enumerate(line for line in f if not line.startswith('#')):
                if j<cfg['burnin'] or (j-cfg['burnin'])%cfg['thin']:continue
                b=m.newick_branch(line.rstrip().split('\t')[-1],np.array(c['carriers']))
                if b is None:edited=True;break
                bounds.append(b)
    if not edited and len(bounds)==cfg['retained_draws']:
        bounds=np.array(bounds);assert np.isfinite(bounds).all() and np.all(bounds[:,1]>=bounds[:,0]) and np.all(bounds>=0)
        rng=np.random.default_rng(seed+1);draw=(bounds[:,0,None]+(bounds[:,1]-bounds[:,0])[:,None]*rng.random((len(bounds),100))).ravel()
        np.savez_compressed(d/'branch_draws.npz',branch_bounds=bounds,mutation_age_draws=draw)
        rec.update(carrier_state_edits=False,retained_branch_draws=len(bounds),allele_age_median=float(np.median(draw)),allele_age_lower95=float(np.quantile(draw,.025)),allele_age_upper95=float(np.quantile(draw,.975)),branch_lower_median=float(np.median(bounds[:,0])),branch_upper_median=float(np.median(bounds[:,1])),sampling_convergence_not_established=True)
    else:rec.update(mapping_usable=False,carrier_state_edits=edited,age_reason='Sampler carrier mismatch or nonsingle branch; retained as missing')
    for suffix in ['.newick','.sites']:
        p=Path(str(prefix)+suffix)
        if p.exists():
            with p.open('rb') as a,gzip.open(str(p)+'.gz','wb') as b:shutil.copyfileobj(a,b)
            p.unlink()
    # Native extraction copies the full chromosome distance file for its
    # likelihood. Retain hash/provenance; remove only this redundant new copy.
    p=Path(str(prefix)+'.dist')
    if p.exists():rec['copied_dist_sha256']=H.digest(p);p.unlink()
    H.write(d/'completion.json',rec)
def references():
    c=H.read(R/'inputs/legacy_contract.json');result=dict(old_moments_SI=c['split']['point_split_generations'])
    p=B/'selection_scans/moments_north_migration_split_20261107/results/point_split_comparison.tsv'
    result['old_moments_IM']=next(float(x['split_generations']) for x in H.rows(p) if x['model']=='IM')
    p=B/'selection_scans/north_moments_explicit_callable_20261108/results/model_comparison_primary.tsv'
    if p.exists():result['corrected_moments_IM2']=next(float(x['split_generations']) for x in H.rows(p) if x['model']=='IM2')
    result['FSC_best']=H.read(R/'inputs/fsc_choice.json')['split_generations']
    return result
def report(_):
    observations=H.rows(R/'inputs/legacy_candidate_mutation_ages.tsv');index={c['id']:c for c in H.cases()};byobs={}
    for i,c in index.items():
        x=H.read(H.directory('age',i)/'completion.json')
        for j in c['observation_indices']:byobs[j]=x
    refs=references();rows=[]
    for j,old in enumerate(observations):
        new=byobs[j];q=dict(old);q.update(unique_mutation_id=new['case']['id'],new_mapping_usable=new['mapping_usable'],new_age_reason=new['age_reason'])
        for key in ['allele_age_median','allele_age_lower95','allele_age_upper95','branch_lower_median','branch_upper_median']:q['new_'+key]=new.get(key,'')
        oldok=bool(old['allele_age_median']);newok='allele_age_median' in new;q.update(old_date_available=oldok,new_date_available=newok,paired_date_available=oldok and newok)
        if oldok and newok:q.update(age_change_generations=new['allele_age_median']-float(old['allele_age_median']),new_over_old_age=new['allele_age_median']/float(old['allele_age_median']))
        rows.append(q)
    H.table(R/'results/old_new_marker_age_comparison.tsv',rows)
    summaries=[]
    for kind in sorted({r['marker_kind'] for r in rows}):
      for target in ['anc','der']:
       for sweep in ['hard','soft']:
        for cut in [0,.5,.6,.7,.8,.9,.95,.99]:
         base=[r for r in rows if r['marker_kind']==kind and r['target']==target and r['diploshic_class']==sweep and float(r['diploshic_winning_score'])>=cut]
         for subset in ['all_frozen_markers','focal_enriched_derived']:
          candidates=base if subset=='all_frozen_markers' else [r for r in base if float(r['target_derived_frequency'])>float(r['observed_derived_frequency_der' if target=='anc' else 'observed_derived_frequency_anc'])]
          for universe in ['paired_dates','available_dates']:
           selected=[r for r in candidates if r['paired_date_available']] if universe=='paired_dates' else candidates
           for version in ['old','new']:
            rr=[r for r in selected if r[version+'_date_available']];prefix='' if version=='old' else 'new_'
            for reference,split in refs.items():
             ages=[float(r[prefix+'allele_age_median']) for r in rr];pre=sum(a>split for a in ages);post=sum(a<split for a in ages)
             ipre=sum(float(r[prefix+'allele_age_lower95'])>split for r in rr);ipost=sum(float(r[prefix+'allele_age_upper95'])<split for r in rr)
             summaries.append(dict(marker_kind=kind,target=target,sweep=sweep,winning_score_cutoff=cut,subset=subset,universe=universe,age_version=version,split_reference=reference,split_generations=split,frozen_marker_observations=len(candidates),dated=len(rr),missing=len(candidates)-len(rr),point_pre=pre,point_post=post,point_equal=len(rr)-pre-post,point_pre_fraction=pre/len(rr) if rr else '',point_post_fraction=post/len(rr) if rr else '',age_interval_pre=ipre,age_interval_post=ipost,age_interval_spans_split=len(rr)-ipre-ipost,median_marker_age=float(np.median(ages)) if ages else ''))
    H.table(R/'results/prepost_sensitivity_summary.tsv',summaries)
    H.write(R/'results/split_references.json',refs)
    # Explicitly separate four comparisons: date rerun with fixed old split,
    # split-only reassignment of old dates, and both changes together.
    paired=[r for r in rows if r['paired_date_available']];H.write(R/'results/age_comparison_summary.json',dict(frozen_observations=len(rows),old_dated=sum(r['old_date_available'] for r in rows),new_dated=sum(r['new_date_available'] for r in rows),paired_observations=len(paired),median_new_over_old_age=float(np.median([r['new_over_old_age'] for r in paired])) if paired else None,mutation_dates_shared_across_group_observations=True,old_shared_sampler_discrepancy_not_erased=True,interpretation='Initial-Ne sensitivity with native 10-iteration re-estimation, not forced FSC N(t) or migration; fixed observed markers are not confirmed causal alleles; intervals conditional on inferred topology and sampling'))
    docs('complete: same-workflow FSC-initialized Relate, fixed-marker ages and factorial pre/post summaries')
    done=dict(state='complete',unique_marker_cases=len(index),marker_observations=len(rows),new_dated=sum(r['new_date_available'] for r in rows),paired_observations=len(paired),FSC_model=H.read(R/'inputs/fsc_choice.json')['model'],only_external_parameter_changed='scalar initial Ne',no_two_population_model=True,other_inputs_and_old_results_unchanged=True,time=time.time())
    H.write(R/'results/completion.json',done);H.write(H.directory('report',1)/'completion.json',done)
def docs(state):
    start='<!-- RELATE_FSC_INITIAL_NE_SENSITIVITY_20261108 -->';end='<!-- /RELATE_FSC_INITIAL_NE_SENSITIVITY_20261108 -->'
    text=start+'\n## Same-workflow North Relate sensitivity to FSC starting Ne, 8 November 2026\n\n'+state+'. Root: `selection_scans/relate_north_fsc_initialNe_sensitivity_20261108/`. User explicitly required copying the previous moments-based pooled workflow, with no two-population model. No IICR/CTMC or migration conversion is used. Reuse exact46diploid/92haplotype inputs, phase, polarization, corrected masks/distances, map, mu1.5e-8, generation1year, frozen5%diPloSHIC FST/iSAFE markers and seed recipes.\n\n'
    if (R/'inputs/fsc_choice.json').exists():
        f=H.read(R/'inputs/fsc_choice.json');text+=f"Selected corrected FSC {f['model']} supplies NROOT={f['initial_haploid_N']:,.1f} haploid gene copies (diploid Ne={f['root_diploid_Ne']:,.1f}); external split {f['split_generations']:,.0f} generations. "
    text+='Previous scalar input was363240.077haploid copies, from twice the mean of two single-clade moments root diploid Ne estimates. FSC NROOT is already haploid, so pass directly without doubling. After initialization, native Relate estimates its own pooled coalescence history for10iterations exactly as before; FSC migration, size epochs and split are not imposed on genealogies. This tests initialization and downstream native workflow sensitivity, not dating under a fixed full FSC demographic model.\n\n'
    text+='FSC final original-data selection gates automatic release; no need to wait for its block bootstraps. Initial14whole-chromosome genealogies→nativepooledcoalescence→fixedmarker mapping→author200branchdraws/burn100/thin2→50retaineddraws and same100uniform-within-branch mixture draws. One newly sampled age per unique mutation is shared across target/window observations. Historical duplicate samplers are retained and differences are not claimed as independent population-specific mutation ages; no convergence guarantee is newly asserted. Mapping/carrier failures remain missing, never replaced by another allele. Tables compare old/new dates with the old and FSC split thresholds separately, plus corrected moments point reference, same-marker intersection, all available dates, hard/soft/target groups, original support thresholds and focal-enriched subset. Split-point sensitivity is distinct from age-interval ambiguity; no unprovided FSC split CI is invented. All original analyses and stop states remain unchanged.\n'+end+'\n\n'
    for p in [R/'README.md',B/'23_relate_tmrca_sweep_windows.md',B/'03_demographic_history_and_colonization.md',B/'20_current_chapter_results_summary.md']:
        old=p.read_text() if p.exists() else ''
        if start in old:a,tail=old.split(start,1);_,b=tail.split(end,1);old=a+b.lstrip('\n')
        p.write_text(text+old)
def tick():
    if H.stopped():H.write(R/'results/status.json',dict(state='user_stopped'));return
    if (R/'results/completion.json').exists():H.write(R/'results/status.json',H.read(R/'results/completion.json'));return
    if not bind_fsc():
        H.write(R/'results/status.json',dict(state='waiting_for_FSC_original_data_model_selection',FSC_status=H.read(FSC/'results/status.json'),prepared=True,other_analysis_unchanged=True,time=time.time()));return
    if not H.ensure('initial',list(range(1,15))):state='initial_genealogies'
    elif not H.ensure('coalescence',[1]):state='pooled_coalescence'
    elif not H.ensure('mapping',list(range(1,15))):state='marker_mapping'
    elif not H.ensure('age',list(range(1,len(H.cases())+1))):state='marker_ages'
    elif not H.ensure('report',[1]):state='report'
    else:state='complete'
    H.write(R/'results/status.json',dict(state=state,time=time.time(),FSC_model=H.read(R/'inputs/fsc_choice.json')['model'],initial_haploid_N=configuration()['initial_haploid_N'],completed={s:len(list((R/'runs').glob(s+'_*/completion.json'))) for s in ['initial','coalescence','mapping','age','report']},unique_markers=len(H.cases()),monitor=os.environ.get('SLURM_JOB_ID'),concurrency_cap=None))
def main():
    H.verify();stage=sys.argv[1]
    if H.stopped():return
    if stage in ['initial','coalescence','mapping','age','report']:
        i=int(sys.argv[2]);d=H.directory(stage,i);d.mkdir(parents=True,exist_ok=True)
        with (d/'lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            if H.done(stage,i):return
            input_check();dict(initial=initial,coalescence=coalescence,mapping=mapping,age=age,report=report)[stage](i)
    elif stage=='tick':
        with (R/'design/controller.lock').open('a') as lock:
            try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError:return
            tick()
    elif stage=='monitor':
        begun=time.time()
        while time.time()-begun<22*3600:
            if H.stopped() or (R/'results/completion.json').exists():return
            p=subprocess.run([sys.executable,'-I','-B',str(Path(__file__).resolve()),'tick'],capture_output=True,text=True)
            if p.returncode:H.append(R/'results/monitor_errors.jsonl',dict(time=time.time(),stderr=p.stderr[-5000:]))
            time.sleep(45)
        H.launch_monitor(after=os.environ.get('SLURM_JOB_ID'))
    else:raise ValueError(stage)
if __name__=='__main__':main()
