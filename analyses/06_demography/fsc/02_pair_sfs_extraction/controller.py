"""Shared three-pair SFS audit and automatic Coast/South FSC→moments release."""
from pathlib import Path
import json,hashlib,importlib.util,os,sys,csv,time,subprocess,fcntl,itertools,collections,shutil
import numpy as np

B=Path(__file__).resolve().parents[3];R=Path(__file__).resolve().parents[1]
SELF=Path(__file__).resolve();PY=B/'tools/coast_demography_env/bin/python'
VCF=B/'diversity_4fold_callable_no_maf_662_corrected/vcf/guttatus_662.fourfold.callable.no_maf.merged.vcf.gz'
NORTH=B/'selection_scans/slim_north_demography_four_models_q100_20261106'
ACTIVE={'RUNNING','PENDING','CONFIGURING','COMPLETING','REQUEUED','SUSPENDED','RESIZING'}
def read(p):return json.loads(Path(p).read_text())
def write(p,j):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);q=p.with_name(p.name+f'.{os.getpid()}.tmp');q.write_text(json.dumps(j,indent=2,allow_nan=False)+'\n');q.replace(p)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(p,name):
    s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def stopped():return (R/'design/USER_STOPPED.json').exists()
def verify():
    for p,h in read(R/'design/source_hashes.json').items():assert sha(p)==h,p
    for x in read(R/'design/input_identity.json'):
        s=Path(x['path']).stat();assert s.st_size==x['size'] and s.st_mtime_ns==x['mtime_ns'],x['path']
def configs():return read(R/'design/pairs.json')
def destination(stage,i):return R/'results'/f'{stage}_{i:02d}.json'

def setup():
    from cyvcf2 import VCF as Reader
    if (R/'design/prepared.json').exists():verify();return
    cfg=configs();v=Reader(str(VCF));names=set(v.samples);contigs=dict(zip(v.seqnames,v.seqlens));assert len(names)==662;v.close()
    blocks=read(NORTH/'design/blocks.json');shards=read(NORTH/'design/shards.json')
    assert all(contigs[x['chrom']]==x['length'] for shard in shards for x in shard)
    identity=[]
    for p in [VCF,Path(str(VCF)+'.csi')]:
        st=p.stat();identity.append(dict(path=str(p),size=st.st_size,mtime_ns=st.st_mtime_ns))
    tasks=[];all_samples=[]
    for pair,c in cfg.items():
        root=Path(c['data_root']);samples=[]
        for g,n in [(c['anc'],c['nA']),(c['der'],c['nD'])]:
            p=B/'selection_scans/six_focal_groups/samples'/f'{g}.samples.txt';ss=p.read_text().split();assert len(ss)==n and len(set(ss))==n and set(ss)<=names;samples.append(ss)
            st=p.stat();identity.append(dict(path=str(p),size=st.st_size,mtime_ns=st.st_mtime_ns))
        assert not set(samples[0])&set(samples[1]);all_samples+=samples[0]+samples[1]
        write(root/'design/samples.json',samples);write(root/'design/blocks.json',blocks);write(root/'design/shards.json',shards)
        write(root/'design/input_identity.json',dict(VCF=str(VCF),samples=samples,source='Same corrected662all-position fourfold VCF as North',missingness='Minimum20called chromosomes/group;<20%joint missingness;partial diploid entirely missing'))
        for i,shard in enumerate(shards,1):tasks.append(dict(id=len(tasks)+1,pair=pair,shard=i))
    assert len(set(all_samples))==131
    write(R/'design/extract_tasks.json',tasks);write(R/'design/input_identity.json',identity)
    write(R/'design/contract.json',dict(authorized=True,scope='Shared three-pair fourfold SFS audit;new Coast/South N3 FSC and moments inference',
        samples={p:dict(anc=c['nA'],der=c['nD']) for p,c in cfg.items()},
        source=str(VCF),same_source_and_pipeline_for_all3pairs=True,North_refit=False,
        projection=[20,20],globally_folded=True,explicit_invariant_records_only=True,physical_blocks_bp=1000000,
        block_roles='Exact original North353physical-block grid and preassigned20%holdouts',minimum_callable_sites_per_block=1000,
        models=['SI','IM','AM','SC'],Ne_epochs_each_group=3,active_migration_epochs=2,bidirectional_migration=True,
        Ne_diploid_bounds=[100,1e7],split_bounds_generations=[1000,5e6],migration_bounds=[1e-8,1e-3],mu=1.5e-8,generation_years=1,
        FSC=dict(starts_per_model=100,refinements_per_model=10,rescores_per_finalist=5,genealogies_per_score=5000000,cores=30,bootstraps=100,starts_per_bootstrap=10,refine_per_bootstrap=2),
        moments=dict(starts_per_model=100,refinements_per_model=10,native_FSC_crossscores=12,bootstraps=100,bootstrap_starts=5,North_stability_gate_preserved=True),
        input_release_gate='Independent all-position annotation/codon audit and exact original North SFS reproduction;report raw and projected variant/invariant fractions',
        age_outlier_policy='Report repeatability,MonteCarlo precision,heldout fit and competing models;no fit excluded solely because its split age is old',
        no_classifier_background_changes=True,no_new_SLiM=True,no_artificial_concurrency_cap=True,
        sources=['https://doi.org/10.1093/bioinformatics/btab468','https://momentsld.github.io/moments/sfs/inference.html']))
    paths=list((R/'software').glob('*.py'))+[R/'design/pairs.json',R/'design/contract.json',R/'design/extract_tasks.json',NORTH/'design/blocks.json',NORTH/'design/shards.json']
    paths+=list((R/'data').glob('*/software/*.py'))+list((R/'data').glob('*/design/*.json'))+[Path(str(VCF)+'.csi')]
    write(R/'design/source_hashes.json',{str(p):sha(p) for p in paths})
    write(R/'design/prepared.json',dict(state='prepared',extract_tasks=len(tasks),shared_block_grid=True,source_sample_count=662))

def extraction(i):
    from cyvcf2 import VCF as Reader
    verify();t=read(R/'design/extract_tasks.json')[i-1];c=configs()[t['pair']];root=Path(c['data_root'])
    if destination('extract',i).exists():return
    aa,dd=read(root/'design/samples.json');v=Reader(str(VCF),samples=aa+dd);order=[v.samples.index(s) for s in aa+dd]
    st=load(root/'software/observables.py','observed_'+t['pair']);resolve=load(R/'software/native_coordinates.py','native_coordinates').resolve_coordinate
    shard=read(root/'design/shards.json')[t['shard']-1];allblocks=read(root/'design/blocks.json');report=[];start=time.time()
    for contig in shard:
        blocks=[x for x in allblocks if x['chrom']==contig['chrom']];current=0;positions=[];genotypes=[];seen=collections.Counter()
        mask=np.zeros(contig['length'],dtype=bool)
        bed=B/f'diversity_4fold_callable_no_maf_662/annotation_derived_4fold/by_chr/{contig["chrom"]}.fourfold.degeneracy_col5eq4.bed'
        if bed.exists():
            coords=np.loadtxt(bed,usecols=1,dtype=np.int32,ndmin=1);mask[coords]=True
        def flush(block):
            out=root/f'inputs/blocks/block_{block["id"]:04d}';out.mkdir(exist_ok=True)
            gg=np.asarray(genotypes,dtype=np.int8).reshape(-1,c['nA']+c['nD'],2);pp=np.asarray(positions,dtype=np.int32)
            if len(gg):_,fold=st.sfs(gg)
            else:fold=np.zeros((21,21))
            summary=st.scalar_summaries(fold,len(gg)) if len(gg) else dict(callable_sites=0)
            row=dict(block,**summary,eligible=len(gg)>=1000,filters=dict(seen))
            if not (out/'inventory.json').exists():
                np.savez_compressed(out/'observation.npz',positions=pp,genotypes=gg,missing_diploids=(gg<0).any(2))
                np.savez_compressed(out/'summaries.npz',folded=fold)
                write(out/'inventory.json',row)
            else:assert read(out/'inventory.json')==row,'Checkpoint differs'
            report.append(row)
        for coordinate,records_iter in itertools.groupby(v(contig['chrom']),key=lambda x:x.POS):
            records=list(records_iter);pos=coordinate-1
            while current<len(blocks) and pos>=blocks[current]['end0']:
                flush(blocks[current]);current+=1;positions.clear();genotypes.clear();seen.clear()
            assert current<len(blocks),('Coordinate outside header',contig['chrom'],coordinate)
            seen['source_records']+=len(records);seen['unique_coordinates']+=1
            seen['source_ALT_record']+=sum(bool(x.ALT) for x in records);seen['source_invariant_record']+=sum(not x.ALT for x in records)
            g,reason=resolve(records,order);seen[reason]+=1
            if g is None:continue
            assert mask[pos],('Accepted simple-base site outside annotation-derived fourfold mask',contig['chrom'],coordinate)
            called=g[g>=0];variable=bool(np.any(called==0) and np.any(called==1))
            seen['resolved_joint_variable' if variable else 'resolved_monomorphic' if len(called) else 'resolved_no_called_genotype']+=1
            g,keep=st.ascertain(g[None,:,:]);g=g[0]
            if not keep[0]:seen['pair_callability_failed']+=1;continue
            selected=[x for x in records if bool(x.ALT)] or records
            if selected[0].ALT and not any(x.QUAL is not None and x.QUAL>=30 for x in selected):seen['accepted_variant_QUAL_below30']+=1
            complete=(g>=0).all(1)
            try:
                dp=selected[0].format('DP')[order,0]
                seen['accepted_called_GT_DP_below3']+=int(np.sum(complete&(dp<3)))
            except (KeyError,TypeError):seen['DP_annotation_unavailable']+=1
            seen['accepted_joint_variable' if variable else 'accepted_monomorphic']+=1
            positions.append(pos-blocks[current]['start0']);genotypes.append(g.copy())
            if seen['unique_coordinates']%50000==0:write(R/f'results/extract_{i:02d}_progress.json',dict(pair=t['pair'],chrom=contig['chrom'],position=coordinate,seconds=time.time()-start))
        while current<len(blocks):flush(blocks[current]);current+=1;positions.clear();genotypes.clear();seen.clear()
    v.close();write(destination('extract',i),dict(state='complete',pair=t['pair'],blocks=report,seconds=time.time()-start))

def assemble(pair):
    c=configs()[pair];root=Path(c['data_root']);rows=[]
    for t in read(R/'design/extract_tasks.json'):
        if t['pair']==pair:rows+=read(destination('extract',t['id']))['blocks']
    eligible=[x for x in rows if x['eligible']];assert sum(x['role']=='fit' for x in eligible)>=20 and sum(x['role']=='heldout' for x in eligible)>=5
    write(root/'inputs/eligible_blocks.json',eligible)
    raw=collections.Counter();accepted=collections.Counter();arr=[]
    for row in rows:raw.update(row['filters'])
    for row in eligible:accepted.update(row['filters']);arr.append(np.load(root/f'inputs/blocks/block_{row["id"]:04d}/summaries.npz')['folded'])
    fs=np.sum(arr,axis=0);length=float(fs.sum());mono=float(fs[0,0]+fs[20,20]);variable=length-mono
    result=dict(pair=pair,all_physical_blocks=len(rows),eligible_blocks=len(eligible),roles={s:sum(x['role']==s for x in eligible) for s in ['fit','heldout']},
        all_filtered_records=dict(raw),fitting_and_heldout_eligible_block_records=dict(accepted),
        observed_jointly_variable_sites=accepted['accepted_joint_variable'],observed_monomorphic_sites=accepted['accepted_monomorphic'],
        observed_variant_fraction=accepted['accepted_joint_variable']/(accepted['accepted_joint_variable']+accepted['accepted_monomorphic']),
        projected_total_sites=length,projected_variable_sites=variable,projected_invariant_sites=mono,projected_variable_fraction=variable/length,
        explicit_invariants_only=True,source_mask_membership_verified_for_every_coordinate=True)
    write(root/'results/SFS_inventory.json',result)
    return fs,eligible,result

def audit_inputs():
    if (R/'results/three_pair_input_QA.json').exists():return read(R/'results/three_pair_input_QA.json')['passed']
    rows=[]
    for pair in configs():
        fs,blocks,report=assemble(pair);rows.append(report)
        if pair=='north':
            fromfile=lambda p:np.fromstring(' '.join(p.read_text().splitlines()[2:]),sep=' ').reshape(21,21)
            root=Path(configs()['north']['data_root']);parities=[]
            for role in ['fit','heldout']:
                actual=sum((np.load(root/f'inputs/blocks/block_{b["id"]:04d}/summaries.npz')['folded'] for b in blocks if b['role']==role),np.zeros((21,21)))
                expected=fromfile(B/f'fsc_north_corrected_fourfold_20261107/inputs/{role}_MSFS.obs')
                parities.append(dict(role=role,passed=bool(np.allclose(actual,expected,rtol=1e-10,atol=1e-7)),max_absolute_difference=float(np.max(np.abs(actual-expected)))))
            report['exact_original_North_SFS_parity']=parities
    annotation=read(R/'results/annotation_QA.json')
    parity=all(x['passed'] for row in rows if row['pair']=='north' for x in row['exact_original_North_SFS_parity'])
    quality=all(row['all_filtered_records'].get('accepted_variant_QUAL_below30',0)==0 and row['all_filtered_records'].get('accepted_called_GT_DP_below3',0)==0 for row in rows)
    passed=annotation['passed'] and parity and quality
    result=dict(state='complete',passed=passed,identical_extractor_all3pairs=True,original_North_SFS_reproduced=parity,annotation_codon_strand_coordinates_passed=annotation['passed'],variant_quality_and_GT_depth_checks_passed=quality,pairs=rows,time=time.time())
    write(R/'results/three_pair_input_QA.json',result);return passed

def submit(stage,ids,mem=4,hours=4):
    assert not stopped();resource=load(B/'scripts/20261106_resource_autorecovery.py','resources');part=resource.partition(mem,hours)
    expression=','.join(map(str,ids));path=R/'jobs'/f'{stage}_{time.time_ns()}.sbatch'
    path.write_text(f'''#!/bin/bash
#SBATCH --job-name=cs4f_{stage}
#SBATCH --partition={part}
#SBATCH --cpus-per-task=1
#SBATCH --mem={mem}G
#SBATCH --time={hours}:00:00
#SBATCH --nice=1000
#SBATCH --requeue
set -euo pipefail
cd {B}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
{PY} -u -I -B {SELF} {stage} "$SLURM_ARRAY_TASK_ID"
''')
    args=['sbatch','--parsable','--array='+expression,'--output='+str(R/'logs/%x_%A_%a.out'),'--error='+str(R/'logs/%x_%A_%a.err'),str(path)]
    job=subprocess.check_output(args,text=True).strip().split(';')[0]
    with (R/'design/jobs.jsonl').open('a') as f:f.write(json.dumps(dict(job=job,stage=stage,ids=ids,mem=mem,hours=hours,time=time.time()))+'\n')
    return job

def ensure(stage,ids):
    done=lambda i: (R/'results/annotation_QA.json').exists() and read(R/'results/annotation_QA.json')['passed'] if stage=='annotation' else destination(stage,i).exists()
    ledger=[json.loads(x) for x in (R/'design/jobs.jsonl').read_text().splitlines()] if (R/'design/jobs.jsonl').exists() else []
    latest={i:j for j in ledger if j['stage']==stage for i in j['ids']}
    fresh=[i for i in ids if i not in latest and not done(i)]
    if fresh:submit(stage,fresh)
    missing=[i for i in ids if i in latest and not done(i)];attention=[]
    if missing:
        jobs=sorted({latest[i]['job'] for i in missing});out=subprocess.check_output(['sacct','-X','-j',','.join(jobs),'-n','-P','--format=JobID,State'],text=True)
        states={x.split('|')[0]:x.split('|')[1].split()[0].rstrip('+') for x in out.splitlines() if '|' in x}
        live=set(subprocess.check_output(['squeue','-u','ps2327','-h','-r','-o','%i'],text=True).splitlines())
        for i in missing:
            j=latest[i];key=f'{j["job"]}_{i}';state=states.get(key,'UNKNOWN')
            if key in live or state in ACTIVE or state=='UNKNOWN':continue
            if state=='OUT_OF_MEMORY':submit(stage,[i],j['mem']*2,j['hours'])
            elif state=='TIMEOUT':submit(stage,[i],j['mem'],j['hours']*2)
            elif state in ['PREEMPTED','NODE_FAIL','BOOT_FAIL']:submit(stage,[i],j['mem'],j['hours'])
            else:attention.append(dict(case=i,job=key,state=state,reason='Input/code or validation failure;held for diagnosis'))
    write(R/f'results/attention_{stage}.json',attention)
    return all(done(i) for i in ids)

def launch_monitor(after=None):
    p=R/'design/monitor_submission.json'
    if p.exists() and after is None:
        j=read(p)['job']
        if subprocess.run(['squeue','-h','-j',j],capture_output=True,text=True).stdout.strip():return j
    args=['sbatch','--parsable','--account=prio_coughlan','--qos=prio_coughlan','--partition=priority','--cpus-per-task=1','--mem=2G','--time=23:00:00','--job-name=cs4f_monitor','--output='+str(R/'logs/monitor_%j.out'),'--error='+str(R/'logs/monitor_%j.err')]
    if after:args+=['--dependency=afterany:'+after]
    args+=['--wrap',f'cd {B}\nexport OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1\nexec {PY} -u -I -B {SELF} monitor']
    job=subprocess.check_output(args,text=True).strip().split(';')[0];write(p,dict(job=job,time=time.time()));return job

def tick():
    verify()
    if stopped():return
    anno=ensure('annotation',[1]);extracted=ensure('extract',list(range(1,len(read(R/'design/extract_tasks.json'))+1)))
    status=dict(annotation_complete=anno,extraction_complete=extracted,extract_complete=sum(destination('extract',i).exists() for i in range(1,len(read(R/'design/extract_tasks.json'))+1)),time=time.time(),monitor=os.environ.get('SLURM_JOB_ID'))
    if anno and extracted and audit_inputs():
        builder=load(R/'software/build.py','builder')
        active=read(R/'design/active_fsc_results.json') if (R/'design/active_fsc_results.json').exists() else {}
        for pair,c in configs().items():
            if pair=='north':continue
            builder.prepare_fsc(pair)
            fsc=Path(active.get(pair,c['fsc_root']));mom=Path(c['moments_root'])
            point_gate=fsc/c.get('fsc_point_gate','results/original_fit_completion.json')
            if point_gate.exists() and not (mom/'design/released.json').exists():
                for stage in ['prepare','fixtures']:
                    # Preparation is immutable and may already have succeeded
                    # before a later fixture/launch was interrupted. Resume
                    # that design; fixtures and launch still verify its hashes.
                    if stage=='prepare' and (mom/'results/preparation.json').exists():continue
                    if stage=='fixtures' and (mom/'design/technical_fixtures.json').exists():
                        assert read(mom/'design/technical_fixtures.json')['passed']
                        continue
                    p=subprocess.run([str(PY),'-u','-I','-B',str(mom/'software'/f'{stage}.py')],cwd=B,stdout=(mom/f'logs/{stage}.log').open('a'),stderr=subprocess.STDOUT)
                    if p.returncode:raise RuntimeError(f'{pair}moments{stage}failed;inspect logs')
                subprocess.run([str(PY),'-u','-I','-B',str(mom/'software/controller.py'),'launch'],cwd=B,check=True,stdout=(mom/'logs/launch.log').open('a'),stderr=subprocess.STDOUT)
                write(mom/'design/released.json',dict(state='launched',time=time.time()))
        active=read(R/'design/active_fsc_results.json') if (R/'design/active_fsc_results.json').exists() else {}
        if all((Path(c['moments_root'])/'results/completion.json').exists() and (Path(active.get(p,c['fsc_root']))/'results/completion.json').exists() for p,c in configs().items() if p!='north'):
            write(R/'results/completion.json',dict(state='complete',pairs=['coast','south'],North_inputs_reproduced=True,active_FSC_results=active,time=time.time()))
    write(R/'results/status.json',status)

def main():
    mode=sys.argv[1]
    if mode=='setup':setup();return
    verify()
    if stopped():return
    if mode=='extract':extraction(int(sys.argv[2]))
    elif mode=='annotation':load(R/'software/annotation_qa.py','annotation').main()
    elif mode=='launch':ensure('annotation',[1]);ensure('extract',list(range(1,len(read(R/'design/extract_tasks.json'))+1)));print('Monitor',launch_monitor(),flush=True)
    elif mode=='tick':tick()
    elif mode=='monitor':
        with (R/'design/monitor.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);start=time.monotonic()
            while time.monotonic()-start<22*3600:
                if stopped() or (R/'results/completion.json').exists():return
                p=subprocess.run([str(PY),'-u','-I','-B',str(SELF),'tick'],capture_output=True,text=True)
                if p.returncode:
                    with (R/'logs/monitor_errors.jsonl').open('a') as f:f.write(json.dumps(dict(time=time.time(),stderr=p.stderr[-6000:]))+'\n')
                time.sleep(45)
        launch_monitor(after=os.environ.get('SLURM_JOB_ID'))
    else:raise ValueError(mode)
if __name__=='__main__':main()
