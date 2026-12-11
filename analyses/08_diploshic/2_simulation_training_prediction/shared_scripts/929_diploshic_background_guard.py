#!/usr/bin/env python3
"""Reject selection runs that substitute part of the validated neutral model."""
import hashlib
import json
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
APPROVED = BASE/'selection_scans/diploshic_validated_neutral_background_20261030'


def approved():
    record=json.loads((APPROVED/'approved_background.json').read_text())
    encoded=json.dumps(record['background'],sort_keys=True,separators=(',',':')).encode()
    assert hashlib.sha256(encoded).hexdigest()==record['sha256'], 'Validated background fingerprint changed'
    return record


def validate_run(root):
    root=Path(root);a=approved();cfg=json.loads((root/'design/contract.json').read_text())
    assert not (root/'design/recombination_transition_hold.json').exists(), 'Superseded unbounded run is held during the user-authorized recombination transition'
    if cfg.get('selection_prior_branch') == 'single_cnn_s001_20261101':
        # Documentation-only deployments can briefly replace the bound driver.
        # Existing simulator processes continue; new guard entries wait safely.
        import time
        lock = BASE/'selection_scans/diploshic_single_cnn_s001_20261101/design/documentation_maintenance.lock'
        deadline = time.monotonic() + 180
        while lock.exists():
            if time.monotonic() > deadline:
                raise RuntimeError('Documentation maintenance did not finish within180seconds')
            time.sleep(.2)
        # Explicit all-six s-prior/single-CNN change; retain the existing own-group
        # neutral binding and separately enforce the newly frozen selection prior.
        import importlib.util
        path = BASE/'selection_scans/diploshic_single_cnn_s001_20261101/software/948_diploshic_single_cnn_s001.py'
        spec = importlib.util.spec_from_file_location('single_cnn_s001_guard', path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module.guard(root)
    if cfg.get('background_family') == 'discoal_literature_single_population':
        # The later user instruction explicitly authorizes new literature rates,
        # between-region mutation variation and broader masks. Keep the old
        # fixed-rate guard intact; bind this isolated branch to its own checks.
        import importlib.util
        path = BASE/'scripts/943_diploshic_literature_training.py'
        spec = importlib.util.spec_from_file_location('literature_background_guard', path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module.guard(root)
    if cfg.get('background_family')=='discoal_native_single_population':
        # Explicit later user instruction permits a NEW native-compatible fit,
        # but only independently accepted fits may unlock actual sweep jobs.
        p=Path(cfg['native_acceptance_path']);accepted=json.loads(p.read_text())
        approximation=accepted.get('state')=='accepted_approximation'
        assert approximation or (accepted.get('state')=='accepted' and accepted.get('all_required_checks_passed') is True)
        assert accepted.get('independent_validation') is True
        source_contract=json.loads(Path(accepted['source_contract']).read_text())
        assert cfg['group']==source_contract['group'],'Demographic fit belongs to a different group'
        assert cfg['sample_diploids']==source_contract['n_diploid'],'Empirical sample count differs from fitted group'
        donors=json.loads((root/'design/mask_donors.json').read_text())
        assert donors and all(d['group']==cfg['group'] for d in donors),'Cross-group observation masks detected'
        feasibility=json.loads((p.parent/'structural_feasibility.json').read_text())
        if approximation:
            auth=json.loads(Path(accepted['user_authorization_path']).read_text())
            assert auth['selection_and_training_authorized'] is True
            assert accepted['approximation_user_authorized'] is True and accepted['best_feasible'] is True
            assert cfg.get('accepted_as_approximation') is True and cfg.get('all_demographic_statistics_fit') is False
            assert accepted['primary_fit_statistics']==auth['primary_fit_statistics']
            assert all(any(x['statistic']==stat for x in accepted['observed_comparison']) for stat in ['heterozygosity_per_callable_bp','FST','FIS'])
        else:
            assert feasibility['intervals_overlap'], 'Single-population structural feasibility failed'
        authority=p.parent.parent/'design/user_authorization.json'
        assert authority.exists(), 'No explicit native-refit authorization record'
        background=accepted['background']
        digest=hashlib.sha256(json.dumps(background,sort_keys=True,separators=(',',':')).encode()).hexdigest()
        assert digest==accepted['background_sha256']==cfg['native_background_sha256']
        for key,value in background.items():
            assert cfg['background'][key]==value, 'Native background changed after acceptance: '+key
        assert cfg['mutation_rate']==1.5e-8 and cfg['mutation_rate_uniform']==[1.5e-8,1.5e-8]
        compatibility=json.loads(Path(cfg['native_compatibility_path']).read_text())
        assert compatibility['state']=='complete' and compatibility['accepted_background_sha256']==digest
        assert all(x['state']=='complete' for x in compatibility['results'])
        assert any('-f' in x['command'] for x in compatibility['results'])
        assert any('-f' not in x['command'] for x in compatibility['results'])
        assert hashlib.sha256((root/'software/873_diploshic_improvement_simulations.py').read_bytes()).hexdigest()==compatibility['core_sha256']
        if background.get('r_truncation'):
            validation=json.loads((p.parent/'bounded_validation_summary.json').read_text())
            assert validation['state']=='accepted' and validation['primary_checks_passed']==5
            assert validation['background_sha256']==digest
            assert validation['distribution']==background['r_truncation']
            assert cfg['bounded_recombination_validation']==str(p.parent/'bounded_validation_summary.json')
            code=root/'software/934_diploshic_recombination_distribution.py'
            assert hashlib.sha256(code.read_bytes()).hexdigest()==validation['distribution_code_sha256']
        return accepted
    assert cfg.get('validated_neutral_background')==a['background'], (
        'Submission blocked: this run does not bind the COMPLETE validated locality model. '
        'A moments Ne curve plus a migration label is not an implementation of that model. '
        'Read 09_hard_soft_sweep_test.md and '+str(APPROVED/'README.md'))
    p=root/'design/structured_selection_validation.json'
    assert p.exists(), 'Submission blocked: full-structure selection implementation has not been validated'
    v=json.loads(p.read_text())
    for name in ['preserves_locality_sampling','preserves_migration_during_selection','neutral_adequacy_passed']:
        assert v.get(name) is True, 'Submission blocked: '+name+' not established'
    assert v.get('state')=='complete' and v.get('background_sha256')==a['sha256']
    implementation=Path(v['selection_implementation_path'])
    assert hashlib.sha256(implementation.read_bytes()).hexdigest()==v['selection_implementation_sha256'], 'Implementation changed since validation'
    return a


def validate_command(command):
    """Necessary checks only; structured-sweep validation remains mandatory."""
    a=approved();b=a['background'];example=json.loads((APPROVED/'neutral_command_example.json').read_text())['command']
    command=list(map(str,command));K=len(b['locality_populations'])
    assert '-p' in command, 'Single-population command would discard validated locality structure'
    i=command.index('-p');j=example.index('-p')
    assert int(command[i+1])==K
    assert command[i+2:i+2+K]==example[j+2:j+2+K], 'Locality sample allocation changed'
    assert '-M' in command and command[command.index('-M')+1]==example[example.index('-M')+1], 'Migration changed'
    def events(x):
        result=[]
        for k,token in enumerate(x):
            if token in ['-en','-ed']:result.append(x[k:k+4])
        return result
    assert events(command)==events(example), 'Size epochs, locality sizes, or structure duration changed'
    assert command[command.index('-t')+1]==example[example.index('-t')+1], 'Mutation-rate scale changed'
    return True
