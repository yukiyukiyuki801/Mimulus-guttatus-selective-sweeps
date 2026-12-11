"""Bind the explicitly authorized coastal refit without claiming old neutral validation."""
from pathlib import Path
import hashlib,json,os
BASE=Path(os.environ.get('CH4_BASE',Path.cwd())).resolve()
RUN=BASE/'selection_scans/diploshic_coast_anc_moments_refit_20261110'
GROUP='coast_anc_node997'

def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def digest(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def validate_run(root):
    root=Path(root);assert root.resolve()==(RUN/'groups'/GROUP/'production').resolve()
    assert not (root/'design/USER_STOPPED.json').exists(),'User stopped replacement'
    cfg=read(root/'design/contract.json');auth=read(RUN/'design/user_authorization.json')
    assert auth['authorized'] is True and auth['group']==cfg['group']==GROUP
    assert cfg['background']==auth['background']==read(root/'design/background.json')
    assert digest(cfg['background'])==auth['history_sha256']
    best=read(cfg['demographic_refit_source'])['model_summary']['three_epoch']['best']['history']
    h=cfg['background']['history'];assert h['reference_diploid_Ne']==best['recent_Ne']
    assert h['moments_root_diploid_Ne']==best['root_Ne']
    assert h['backward_epochs']==[dict(age_generations=0.,Ne=best['recent_Ne']),
        dict(age_generations=best['recent_change_age'],Ne=best['intermediate_Ne']),
        dict(age_generations=best['old_change_age'],Ne=best['root_Ne'])]
    assert cfg['sample_diploids']==23 and cfg['region_bp']==550000 and cfg['target_bp']==50000
    assert cfg['s_log_uniform']==[.001,.1] and cfg['standing_f0_uniform']=={'band05':[1e-8,.05]}
    assert cfg['mutation_rate_uniform']==[7e-9,2.3e-8] and not cfg['recurrent_mutation']
    assert cfg['fixation_age_generations_uniform']==[0,.004*best['recent_Ne']]
    assert cfg['background']['rate_prior']['mean_parameter']==4e-8
    assert cfg['background']['rate_prior']['upper_multiple']==2
    assert all(q['group']==GROUP for q in read(root/'design/mask_donors.json'))
    assert read(root/'results/shared_feature_QA.json')['passed'] is True
    implementation=read(root/'design/implementation_sha256.json')
    for name,expected in implementation['guarded_software'].items():assert sha(root/'software'/name)==expected,name
    assert sha(implementation['discoal_binary'])==implementation['discoal_binary_sha256']
    compatibility=read(root/'results/selection_compatibility.json')
    assert compatibility['state']=='complete' and compatibility['settings_sha256']==digest(cfg['background'])
    assert compatibility['historical_evidence_only'] is True
    for path,expected in read(root/'design/input_binding.json').items():assert sha(path)==expected,path
    # Acceptance is explicit user authorization of this best-fit sensitivity.
    # The old background's neutral adequacy is never relabelled as a new test.
    return auth
