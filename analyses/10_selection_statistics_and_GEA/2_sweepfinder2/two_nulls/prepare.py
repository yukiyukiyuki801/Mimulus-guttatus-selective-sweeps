"""Freeze two neutral models and their common empirical SF2 observation templates."""
from pathlib import Path
import json
import shutil
import sys
import time
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent))
import resource_helpers as H

R,B=H.ROOT,H.B
GROUPS=['north_anc_node672','north_der_node968','coast_anc_node997',
        'coast_der_node1057','south_anc_node1145_noSCH','south_der_node1194']


def main():
    if (R/'design/source_hashes.json').exists():H.verify();return
    old=B/'selection_scans/sweepfinder2_six_groups_20261026'
    continuation=B/'selection_scans/neutral_structure_selfing_fit_20261118/continuation_20261119'
    active=H.read(continuation/'active_group_libraries.json')
    contexts=H.read(old/'design/neutral_contexts.json');sources=[]
    # Build compact, immutable templates; never replace a difficult observed context.
    for chrom in [f'Chr_{j:02d}' for j in range(1,15)]:
        own=[(pair,j,c) for pair,cc in contexts.items() for j,c in enumerate(cc) if c['chrom']==chrom]
        if not own:continue
        with np.load(old/f'inputs/{chrom}/windows.npz') as z:
            mask=np.unpackbits(z['callable_mask_packed'])[:int(z['length'])].astype(bool);allgrid=z['grid']
        missing={}
        for pair in set(v[0] for v in own):
            for target in ['anc','der']:
                group=next(g for g in GROUPS if g.startswith(pair+'_'+target))
                p=old/f'inputs/{chrom}/{group}.missing_patterns.npz'
                with np.load(p) as z:missing[group]={k:z[k].copy() for k in ['window','missing_bits','counts']}
                sources.append(p)
        sources.append(old/f'inputs/{chrom}/windows.npz')
        for pair,j,c in own:
            path=R/f'inputs/contexts/{pair}_{j:03d}.npz'
            local=mask[c['start0']:c['end0']];assert len(local)==550000
            grid=allgrid[(allgrid>c['start0']+250000)&(allgrid<=c['start0']+300000)]-c['start0']
            weights=np.asarray([local[int(p)-1001:int(p)+999].sum() for p in grid],np.int64)
            assert len(grid)>=5 and weights.min()>0 and local[250000:300000].sum()>=10000
            values=dict(mask_packed=np.packbits(local),grid=grid,cell_weights=weights)
            for target in ['anc','der']:
                group=next(g for g in GROUPS if g.startswith(pair+'_'+target));z=missing[group]
                tile=z['window'].astype(np.int64)-c['start0']//50000;keep=(tile>=0)&(tile<11)
                values.update({target+'_tile':tile[keep].astype(np.int16),target+'_bits':z['missing_bits'][keep],target+'_counts':z['counts'][keep]})
            np.savez_compressed(path,**values)
    family_records={};histories=[]
    for gi,group in enumerate(GROUPS):
        config_source=B/f'selection_scans/h12_discoal_structured_comparison_20261119/inputs/configs/{group}.json'
        config=H.read(config_source);H.write(R/f'inputs/configs/{group}.json',config)
        lib=Path(active[group]) if group in active else B/'selection_scans/slim_six_groups_GH_structure_Q20_20261117/selection' if group in ['north_der_node968','south_der_node1194'] else continuation.parent/'selection'
        frozen=lib/(group+'.frozen.json');cfg=H.read(frozen)['config']
        cases=sorted([c for c in H.read(lib/'cases.json') if c['group']==group],key=lambda c:c['index'])
        assert len(cases)==500
        expected=(B/f'selection_scans/six_focal_groups/samples/{group}.samples.txt').read_text().split()
        assert set(expected)==set(cfg['sample_names']) and len(expected)==config['contract']['sample_diploids']
        order=[cfg['sample_names'].index(s) for s in expected]
        records=[];byrole={'library_train':0,'library_heldout':0};pair=group.split('_')[0];target=group.split('_')[1]
        for ordinal,case in enumerate(cases):
            neutral=lib/f'runs/family_{case["index"]:05d}/NEUTRAL';parameters=neutral/'parameters.json'
            if parameters.exists():meta=H.read(parameters)
            else:meta=H.read(neutral/'status.json')
            assert meta['cls']=='NEUTRAL' and meta['group']==group and meta['s_genic_unscaled']==0
            assert 7e-9<=meta['mu']<=2.3e-8 and 0<=meta['r']<=8e-8
            role='train' if case['role']=='library_train' else 'heldout'
            pool=list(range(80)) if role=='train' else list(range(80,100))
            idx=pool[byrole[case['role']]%len(pool)];byrole[case['role']]+=1
            context=contexts[pair][idx]
            records.append(dict(group=group,pair=pair,target=target,family_id=f'{group}:{case["index"]}',ordinal=ordinal,
                role=role,structured_path=str(neutral),structured_parameters=str(parameters),structured_frozen=str(frozen),
                structured_seed=case['seed'],structured_position=int(meta['position']),structured_to_empirical_order=order,
                n_diploids=len(expected),mu=float(meta['mu']),r=float(meta['r']),
                discoal_seed=620000000+gi*1000000+ordinal*1009,
                missingness_seed=720000000+gi*1000000+ordinal*1009,
                context=context,template=str(R/f'inputs/contexts/{pair}_{idx:03d}.npz')))
        assert byrole=={'library_train':400,'library_heldout':100}
        family_records[group]=records
        histories.append(dict(group=group,discoal_history=json.dumps(config['contract']['background']['history']['backward_epochs']),
                structured_history=json.dumps(cfg['history']['backward_epochs']),structured_selfing=cfg['selfing'],
                structured_within_M=cfg['within_M'],structured_Q=cfg['Q'],structured_source=str(frozen)))
        (R/'spectra'/group).mkdir(exist_ok=True)
        shutil.copy2(old/f'spectra/{group}/genome.sfs',R/f'spectra/{group}/genome.sfs')
        sources += [config_source,frozen,lib/'cases.json',Path(config['original_root'])/'software/873_diploshic_improvement_simulations.py']
    units=[];batches=[]
    for background in ['discoal','slim_structure']:
        for group in GROUPS:
            ids=[]
            for record in family_records[group]:
                unit=dict(record,id=len(units)+1,background=background);units.append(unit);ids.append(unit['id'])
            for start in range(0,500,10):
                batches.append(dict(id=len(batches)+1,background=background,group=group,unit_ids=ids[start:start+10]))
    contract=dict(authorized='User:recalibrateSF2 thresholds with(a)diPloSHICneutralmodel(b)SLiMstructuredneutralmodel',
        groups=GROUPS,backgrounds=['discoal','slim_structure'],families_per_group_per_background=500,reference_families=400,heldout_families=100,
        new_forward_SLiM_simulations=0,new_discoal_neutral_regions=3000,context_bp=550000,scored_central_interval=[250000,300000],
        empirical_scan_reused=True,SF2_binary=str(B/'tools/SweepFinder2/SweepFinder2'),native_flag='-lu',
        observation='OriginalSF2 SNPable mask,each50kb tile original missing-pattern distribution,>=ceil(80%*diploids)completecalls,foldedpolymorphisms',
        minimum_central_SNPs=20,minimum_grid_points=5,minimum_central_unmasked_bp=10000,
        point_weights='Actualunmaskedbp ineach2kbcell;neutralfamiliesareindependentunits',
        nominal_FPR=[.01,.05],thresholds_separate=['individual2kbgridscore','central50kbmaximum'],
        bootstrap_replicates=2000,empirical_bootstrap='Paired1Mbblocksstratifiedbychromosome',
        source_roles='Existing400/100familyroles;80train/20heldoutobservationtemplatesdisjointwithinpair',
        nuisance_matching='A/Bsharefrozenmu/r andobservationcontextperfamily;differentgenealogies;oldNeversuschosenstructuredNedifferencesretained',
        no_unassessable_redraw=True,conditional_calibration_not_genome_FDR=True,
        original_empirical_root=str(old),original_empirical_filter80=True,alt50percent_filter_not_reused=True,
        parameter_uncertainty='Conditionalonfrozenworkingbackgrounds;notanewdemographicposteriororproofthatmodelsfit',
        literature=['https://doi.org/10.1093/bioinformatics/btw051','https://github.com/mdegiorgio/SweepFinder2'])
    H.write(R/'design/contract.json',contract);H.write(R/'design/units.json',units);H.write(R/'design/cases.json',batches)
    pd.DataFrame(histories).to_csv(R/'design/background_histories.tsv',sep='\t',index=False)
    sources += [old/'design/config.json',old/'design/neutral_contexts.json',old/'results/calibrated_position_scores.tsv',
                old/'results/empirical_scores_and_ranks.tsv',B/'scripts/864_sweepfinder2_empirical_inputs.py',
                B/'scripts/866_sweepfinder2_neutral.py',B/'scripts/868_sweepfinder2_position_comparison.py',
                B/'scripts/869_sweepfinder2_spectrum_projection.py',B/'tools/SweepFinder2/SweepFinder2']
    sources += list((R/'software').glob('*.py'))+list((R/'inputs/configs').glob('*.json'))
    sources += list((R/'design').glob('*.json'))+list((R/'spectra').glob('*/genome.sfs'))+list((R/'inputs/contexts').glob('*.npz'))
    # Workers verify only their relevant frozen data, avoiding hundreds of
    # redundant whole-empirical-table/template reads on the shared filesystem.
    scientific_inputs=[p for p in sources if p.suffix=='.npz' or p.name in ['calibrated_position_scores.tsv','empirical_scores_and_ranks.tsv']]
    H.write(R/'design/input_hashes.json',{str(p):H.digest(p) for p in scientific_inputs})
    code_and_contracts=[p for p in sources if p not in scientific_inputs]+[R/'design/input_hashes.json']
    H.write(R/'design/source_hashes.json',{str(p):H.digest(p) for p in code_and_contracts})
    H.write(R/'results/preparation.json',dict(state='prepared',units=6000,batches=600,models=2,groups=6,
        new_discoal_neutral_contexts=3000,reused_structured_neutral_histories=3000,time=time.time()))
    print('Prepared6000two-null contexts in600batches;3000native neutraldiscoal regions and3000structuredreuse.')


if __name__=='__main__':main()
