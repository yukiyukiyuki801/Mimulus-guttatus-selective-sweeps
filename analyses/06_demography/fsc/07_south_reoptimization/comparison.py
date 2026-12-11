"""Retain adequacy of every finalist and original-versus-rerun point comparisons."""
import csv,math,time
import numpy as np
def report(c,m):
    cases=c.read(c.R/'design/cases.json');data=c.read(c.R/'inputs/completion.json');metrics=m.metric_func();rows=[]
    for config in c.CONFIGS:
        ranked=list(csv.DictReader((c.R/f'results/models/{config}/rescored_finalists.tsv').open(),delimiter='\t'))
        for q in ranked:
            own=[z for z in cases if z['stage']=='score' and z['config']==config and z['parent_key']==q['source_key']];assert len(own)==5
            probability=np.mean([np.load(c.R/'cases'/z['key']/'expected.npz')['probability'] for z in own],axis=0)
            predicted=metrics(probability,1);out=dict(config=config,rank=int(q['rank']),split_generations=float(q['TSPLIT']),
                log10_likelihood=float(q['log10_likelihood']),MC_SE_log10=float(q['MC_SE']),source_key=q['source_key'])
            passes=[]
            for key in ['pi_A','pi_D','dxy','hudson_Fst']:
                low,high=data['observed_block_bootstrap_95']['heldout'][key];value=predicted[key];inside=low<=value<=high;passes.append(inside)
                out.update({key:value,key+'_heldout_observed':data['metrics']['heldout'][key],key+'_lower':low,key+'_upper':high,key+'_inside':inside})
            out['adequate_all_four_scalars']=all(passes);rows.append(out)
    m.tsv(c.R/'results/all_finalist_adequacy.tsv',rows)
    old=list(csv.DictReader((c.OLD/'results/model_comparison.tsv').open(),delimiter='\t'));new=list(csv.DictReader((c.R/'results/model_comparison.tsv').open(),delimiter='\t'));compare=[]
    for config in c.CONFIGS:
        a=next(q for q in old if q['config']==config);b=next(q for q in new if q['config']==config)
        compare.append(dict(config=config,original_split=float(a['split_generations']),rerun_split=float(b['split_generations']),
            original_AIC=float(a['AIC']),rerun_AIC=float(b['AIC']),rerun_minus_original_AIC=float(b['AIC'])-float(a['AIC']),
            original_heldout_log10_likelihood=float(a['heldout_log10_likelihood']),rerun_heldout_log10_likelihood=float(b['heldout_log10_likelihood']),
            original_adequacy=a['adequate_all_four_scalars'],rerun_adequacy=b['adequate_all_four_scalars'],
            rerun_recovery=b['stable_likelihood_recovery']))
    m.tsv(c.R/'results/original_vs_rerun_models.tsv',compare)
    c.write(c.R/'results/point_sensitivity_comparison.json',dict(time=time.time(),excluded_lineage=c.read(c.R/'design/exclusion.json'),
        original=c.read(c.OLD/'results/original_fit_completion.json')['working_AIC_winner'],rerun=c.read(c.R/'results/original_fit_completion.json')['working_AIC_winner'],
        models=compare,meaning='SameSFSandnativeengine;newoptimizersearchwithonehistoricalwarmlineageomitted,notindependentdatareplication;fulloldagesupportretained'))
