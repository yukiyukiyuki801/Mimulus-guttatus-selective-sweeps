from pathlib import Path
import ast
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import resource_helpers as H
from pooling import OLD,RANGE,INPUT,META


def main():
    inputs={META,RANGE/'design/unit_sets.json',RANGE/'design/sample_metadata_662.tsv',RANGE/'results/unit_vs_control_summary.tsv',
        H.B/'selection_scans/diploshic_sliding50kb_step10kb_20261121/results/window_predictions_all_groups.tsv.gz',
        H.B/'selection_scans/diploshic_structured_neutral_20261121/results/structured_all_truth_predictions.tsv'}
    models=H.read(H.ROOT/'design/models.json');small=set((H.ROOT/'software').glob('*.py'))|set((H.ROOT/'design').glob('*.json'))
    small.add(H.B/'selection_scans/diploshic_sliding50kb_step10kb_20261121/software/analysis.py')
    for group,info in models.items():
        inputs.add(INPUT/group/'design/group_profile.json');inputs.add(H.B/'selection_scans/diploshic_sliding50kb_step10kb_20261121/inputs/groups'/group/'design/group_profile.json')
        inputs.update((OLD/'work/local_site').glob(group+'.Chr_*.npz'));inputs.update((OLD/'work/local').glob(group+'.Chr_*.npz'))
        inputs.update((OLD/'work/c5').glob(group+'.Chr_*.obs.npz'))
        for ch in range(1,15):
            inputs.add(INPUT/group/'features'/f'Chr_{ch:02d}'/'coordinates.json');inputs.add(INPUT/group/'features'/f'Chr_{ch:02d}'/'features.npz')
        inputs.add(Path(info['root'])/'results/evaluation1500/heldout_probabilities.npz')
        small.update(Path(info['model_directory'])/name for name in ['model.json','model.weights.h5','preprocessing.json'])
        small.add(Path(info['feature_source']));small.add(Path(info['training_source']));small.add(INPUT/group/'software/941_diploshic_literature_features.py')
    inputs.update((RANGE/'work/feat').glob('*.npz'))
    inventory=[
        ('L-local','Direct local sampling vs same-n geographic pooling','Repeat all available true-site and merged-population predictions,current shared cutoffs','Primary'),
        ('L-range','Range-wide n6/n8 local populations vs mixed three-clade controls','Re-predict622saved sets;separate ancestry/mask-confounded sensitivity','Sensitivity'),
        ('C5','Sample size alone changes hard/soft assignments','Same-n local/random comparisons built into each primary contrast','Control'),
        ('C3','A soft-leaning classifier creates the pattern','Apply own and paired-clade currentCNNs to the same cached features','Sensitivity'),
        ('C4a','Panmictic demography alone generates soft false calls','Current-rule original discoal heldout neutral/hard/soft reference','Baseline'),
        ('C4b','Expansion/structure makes neutral or hard histories look soft','Revisit with CURRENT selected structured libraries;old ill-fitting spatial prototypes not revived','Conditional model demonstration'),
        ('U1','Hard/soft confusion in structured histories','Current-rule9,000existing structured predictions;all and library-heldout separately','Conditional transfer'),
        ('B2','Carrier backgrounds vary with distance','Inventory old empirical marker proxy;not a direct pooling prediction;no independent origins claim','Descriptive only'),
        ('B10','Geographically localized carrier backgrounds suggest parallel/local sweeps','Inventory old marker-structure proxy;local vs mixed reprediction directly tests sampling sensitivity','Descriptive only'),
        ('M1','Several haplotypes/MLGs explain apparent softness','Inventory frequency patterns;small-n and pooling alter observed count;not mutation origins','Descriptive only'),
        ('H0/H0c/H3','Structure/selfing improves neutral genotype-identity fit','Reuse selected current backgrounds;do not restart neutral tuning or infer selfing biologically','Methods context'),
        ('B4/C4b-A6','Surfing or spatial expansion causes a geographic trend','Do not equate frequency-matched SNPs or stationary island models with a geographic expansion test','Unavailable causal test')]
    H.table(H.ROOT/'results/hypothesis_inventory.tsv',[dict(test=i,hypothesis=h,action=a,role=r) for i,h,a,r in inventory])
    for p in (H.ROOT/'software').glob('*.py'):ast.parse(p.read_text(),filename=str(p))
    print('Freeze',len(inputs),'data files,',round(sum(p.stat().st_size for p in inputs)/1e9,2),'GB',flush=True)
    H.write(H.ROOT/'design/input_hashes.json',{str(p):H.digest(p) for p in sorted(inputs)})
    small.add(H.ROOT/'design/input_hashes.json')
    H.write(H.ROOT/'design/source_hashes.json',{str(p):H.digest(p) for p in sorted(small) if p.name!='source_hashes.json'})
    from documentation import update
    update('prepared; awaiting actual fixtures/predictions')
    print('Frozen; documentation updated',flush=True)


if __name__=='__main__':main()
