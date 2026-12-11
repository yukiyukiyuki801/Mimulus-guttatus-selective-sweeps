"""Clone the tested North engines with new pair roots and sample metadata."""
from pathlib import Path
import ast,json,shutil,hashlib,importlib.util
BASE=Path(__file__).resolve().parents[3]
ROOT=Path(__file__).resolve().parents[1]
def read(p):return json.loads(p.read_text())
def write(p,j):p.write_text(json.dumps(j,indent=2)+'\n')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def function_replace(s,name,body):
    node=next(n for n in ast.parse(s).body if isinstance(n,ast.FunctionDef) and n.name==name)
    lines=s.splitlines();return '\n'.join(lines[:node.lineno-1]+body.strip().splitlines()+lines[node.end_lineno:])+'\n'
def load(p,name):
    spec=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def skeletons():
    configs=read(ROOT/'design/pairs.json')
    for pair,cfg in configs.items():
        if pair=='north':continue
        fsc=Path(cfg['fsc_root']);mom=Path(cfg['moments_root'])
        source=BASE/'fsc_north_reoptimization_20261109/software/controller.py';s=source.read_text()
        s=s.replace("OLD=B/'fsc_north_corrected_fourfold_20261107'", "OLD=B/'fsc_north_corrected_fourfold_20261107'\nMASTER=B/'selection_scans/coast_south_fourfold_demography_20261110'")
        s=s.replace('fsc_reoptimization_20261109_',f'fsc_{pair}_20261110_')
        s=s.replace('--cpus-per-task=30\',',"--cpus-per-task=30','--nice=1000',")
        s=s.replace('fscR_worker',f'{pair}fsc_worker').replace('fscR_monitor',f'{pair}fsc_monitor')
        s=s.replace('m.ROOT=R;m.BASE=B;m.SELF=SELF;m.PY=PY;m.CONFIGS=CONFIGS','m.ROOT=R;m.BASE=B;m.SELF=SELF;m.PY=PY;m.CONFIGS=CONFIGS\n    m.SOURCE=Path(read(R/\'design/contract.json\')[\'data_source\'])')
        s=s.replace('if len(starts)<160:','if len(starts)<400:').replace('point_starts=160','point_starts=400')
        s=s.replace("init=t['init']) for t in tasks if t['replicate']==1]", "**({'init':t['init']} if t.get('init') else {})) for t in tasks if t['replicate']==1]")
        s=s.replace('remaining156releaseautomatically','remaining396releaseautomatically')
        s=s.replace("scope='user-requested optimizer-lineage-exclusion sensitivity'","scope='Fresh same-design paired fourfold demographic inference'")
        s=s.replace('historical902k_optimizer_lineage_not_reused=True','historical_optimizer_lineage_exclusion=False')
        s=s.replace('historical_point_excluded_from_reuse_only=True','historical_point_excluded_from_reuse_only=False')
        s=s.replace('analysis_is_sensitivity_not_proof_historical_point_incorrect=True','fresh_pair_analysis=True')
        s=s.replace('original_optimizer_lineage_omitted_from_reuse=read(R/\'design/exclusion.json\')','no_historical_optimizer_lineage_excluded=True')
        s=function_replace(s,'docs',"""def docs(state):
    helper=module('shared_pair_documentation',MASTER/'software/support.py')
    helper.docs(R,'FSC',state)
""")
        ast.parse(s);(fsc/'software/controller.py').write_text(s)
        shutil.copyfile(BASE/'fsc_north_reoptimization_20261109/software/native_workflow.py',fsc/'software/native_workflow.py')
        # The moments biological/numerical model is byte-identical to North.
        parent=BASE/'selection_scans/north_moments_fsc_matched_3epoch_20261109/software'
        for n in ['models.py','resource_helpers.py','controller.py','prepare.py','fixtures.py']:
            s=(parent/n).read_text()
            s=s.replace("FSC=B/'fsc_north_corrected_fourfold_20261107'",f"FSC=B/'{fsc.name}'")
            s=s.replace("fsc = B/'fsc_north_corrected_fourfold_20261107'",f"fsc = B/'{fsc.name}'")
            s=s.replace('nmf3',pair+'mf3').replace('2026110919',str(cfg['seed']))
            if n=='resource_helpers.py':s=s.replace('#SBATCH --requeue','#SBATCH --nice=1000\n#SBATCH --requeue')
            if n=='controller.py':
                s=function_replace(s,'docs',"""def docs(state):
    helper=H.module('shared_pair_documentation',B/'selection_scans/coast_south_fourfold_demography_20261110/software/support.py')
    helper.docs(R,'moments',state)
""")
            if n=='prepare.py':
                s=s.replace("groups=['north_anc', 'north_der'], ancestral_diploids=18, derived_diploids=28,",f"pair='{pair}',groups=['{cfg['anc']}', '{cfg['der']}'], ancestral_diploids={cfg['nA']}, derived_diploids={cfg['nD']},")
                s=s.replace('blocks=257, fitting_blocks=205, heldout_blocks=52,',"blocks=old['blocks'],fitting_blocks=old['fitting_blocks'],heldout_blocks=old['heldout_blocks'],")
                s=s.replace('User9November2026: test moments with design identical to FSC, N3 only','User10November2026:extend exact North paired fourfold FSC/moments design to Coast and South,N3only')
                s=s.replace("sources=list((R/'software').glob('*.py'))+", "sources=[B/'selection_scans/coast_south_fourfold_demography_20261110/software/support.py']+list((R/'software').glob('*.py'))+")
            if n=='fixtures.py':
                s=s.replace("assert blocks['spectra'].shape==(257,21,21)","assert blocks['spectra'].shape==(summary['blocks'],21,21)")
                s=s.replace("assert sum(blocks['roles']=='fit')==205 and sum(blocks['roles']=='heldout')==52", "assert sum(blocks['roles']=='fit')==summary['roles']['fit'] and sum(blocks['roles']=='heldout')==summary['roles']['heldout']")
            ast.parse(s);(mom/'software'/n).write_text(s)
        assert (mom/'software/models.py').read_bytes()==(parent/'models.py').read_bytes()
    write(ROOT/'design/engine_skeletons.json',dict(complete=True,N3_templates_and_native_worker_retained=True,moments_model_byte_identical=True))

def prepare_fsc(pair):
    cfg=read(ROOT/'design/pairs.json')[pair];r=Path(cfg['fsc_root'])
    if (r/'design/released.json').exists():return
    C=load(r/'software/controller.py','pair_fsc_'+pair)
    # Freeze the new pair's data source before invoking unchanged native preparation.
    base=read(BASE/'fsc_north_reoptimization_20261109/design/contract.json')
    for key in ['exclusion','exact_nonexcluded_warm_starts','perturbed_nonexcluded_warm_starts','core_update_20261108']:base.pop(key,None)
    base.update(pair=pair,authorized_by='User10November2026:matched fourfold FSC/moments for Coast and South',
        scope='Fresh paired demographic inference with exact North N3 design;no historical age exclusion',
        data_source=cfg['data_root'],samples=dict(ancestral_diploids=cfg['nA'],derived_diploids=cfg['nD']),
        starts_per_configuration=100,fresh_native_global_starts=100,Ne_epoch_comparison=[3])
    C.write(r/'design/contract.json',base);m=C.native();m.prepare()
    info=C.read(r/'inputs/completion.json');base.update(blocks=info['blocks'],fitting_blocks=info['roles']['fit'],heldout_blocks=info['roles']['heldout'])
    C.write(r/'design/contract.json',base)
    tasks=[dict(config=name,replicate=i,init=None,initialization='fresh_native_global_log_search',seed=C.seed(f'start/{name}/{i:04d}')) for name in C.CONFIGS for i in range(1,101)]
    C.write(r/'design/initial_tasks.json',tasks);C.write(r/'design/exclusion.json',dict(exclusion=False,no_age_region_forbidden=True))
    paths=list((r/'software').glob('*.py'))+[r/'design/contract.json',r/'design/initial_tasks.json',BASE/'tools/fsc27_env/bin/fsc27093',ROOT/'software/support.py']+list((r/'design/models').glob('*/north.*'))
    bindings=C.read(r/'design/source_hashes.json');bindings.update({str(p):C.digest(p) for p in paths});C.write(r/'design/source_hashes.json',bindings)
    helper=load(ROOT/'software/support.py','pair_fixture_support');C.write(r/'design/technical_fixtures.json',helper.check_fsc(r,m,cfg))
    C.verify();m.ensure_new([m.case(name,'start',1,n=100000,loops=60) for name in C.CONFIGS]);monitor=C.submit_monitor()
    C.write(r/'design/released.json',dict(state='launched',retained_first_main_cases=4,subsequent_starts=396,monitor=monitor))
    C.docs('Firstfourretainednativeoptimizationsrunning;all400freshstarts and automatic refinement,rescoring and bootstrap continuation authorized')

if __name__=='__main__':skeletons()
