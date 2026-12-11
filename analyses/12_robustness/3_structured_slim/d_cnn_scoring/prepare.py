"""Freeze each group's current CNN and the selected structured neutral cases."""
from pathlib import Path
import sys,time,csv
sys.path.insert(0,str(Path(__file__).resolve().parent))
import resource_helpers as H


def main():
    R,B=H.ROOT,H.B
    if (R/'design/source_hashes.json').exists():H.verify();return
    source=B/'selection_scans/h12_structured_six_scales_20261121'
    after=B/'selection_scans/h123_g123_fixed500_20261121/results/completion.json'
    info=H.read(source/'design/group_sources.json')
    registry=H.read(B/'selection_scans/diploshic_active_group_results_20261110.json')['groups']
    comparison=B/'selection_scans/diploshic_six_group_comparison_20261110/results'
    inventory={q['group']:q for q in H.rows(comparison/'input_inventory.tsv')}
    models={};files=[]
    for g,v in info.items():
        root=Path(registry[g]['root']);model=root/'models/old_recipe_01'
        prep=H.read(model/'preprocessing.json')
        assert prep['class_order']==['hard','neutral','soft','linkedSoft','linkedHard']
        assert len(prep['feature_medians'])==132
        feature=root/'software/922_diploshic_diversity_refinement.py'
        training=root/'software/874_diploshic_improvement_train.py'
        cutoff=float(inventory[g]['minimum_mask_callable_fraction'])
        models[g]=dict(root=str(root),model_directory=str(model),feature_source=str(feature),training_source=str(training),
                       min_callable_each_subwindow=cutoff,class_order=prep['class_order'])
        files += [feature,training,model/'model.json',model/'model.weights.h5',model/'preprocessing.json',
                  root/'libraries/model_selection/neutral.npz',Path(v['donors'])]
    cases=H.read(source/'design/cases.json')
    for c in cases:c.pop('parent_score',None)
    contract=dict(authorized='After H123/G123 finishes, apply each existing frozen diPloSHIC to new structured SLiM neutral backgrounds and redo relevant neutral-artifact hypothesis tests',
        groups=list(info),dependency=str(after),families_per_group=500,total_neutral_histories=3000,
        true_class='NEUTRAL',predicted_classes=['hard','neutral','soft','linkedSoft','linkedHard'],
        new_training=False,new_simulations=False,new_phasing=False,
        features='Exact active production922 12stats x11physical50kbsubwindows across550kb; original feature normalization',
        observation='Same donor chosen by original familyseed+11. Reproduce diPloSHIC production/U1: mask positions first, then cyclic donor diploid missingness on masked rows, then native feature SNP/missingness rule. This ordering differs from the saved SLiM phase observer and is explicit.',
        scoring='Own-group old_recipe_01 frozen Keras model; original training medians and global mean/std. No RF, retraining or ensemble.',
        denominator='All500neutral histories/group retained; report full panel and original empirical-callability subset separately;100SLiM-heldout subset separately',
        supports=[0,.5,.6,.7,.8,.9,.95,.99],central_sweep_score='P(hard)+P(soft);reported separately from winning class score',
        baseline='Current same-model discoal model_selection300neutral vectors; reproduce stored neutral confusion exactly',
        limitations='Whole working background differs in locality structure/selfing and some Ne histories, not a pure structure effect. Conditional simulation error rates, not empirical false-discovery fractions or corrected true prevalence. North-derived old U1 overlaps previously inspected histories.',
        sources=['https://doi.org/10.1534/g3.117.300499','https://doi.org/10.1534/genetics.118.301502'])
    H.write(R/'design/contract.json',contract);H.write(R/'design/models.json',models)
    H.write(R/'design/group_sources.json',info);H.write(R/'design/cases.json',cases)
    files += [source/'design/group_sources.json',comparison/'confusion.tsv',comparison/'input_inventory.tsv']
    files += list((R/'software').glob('*.py'))+[R/'design'/n for n in ['contract.json','models.json','group_sources.json','cases.json']]
    H.write(R/'design/source_hashes.json',{str(p):H.digest(p) for p in files})
    H.write(R/'results/status.json',dict(state='waiting_for_H123_G123_completion',dependency=str(after),time=time.time()))


if __name__=='__main__':main()
