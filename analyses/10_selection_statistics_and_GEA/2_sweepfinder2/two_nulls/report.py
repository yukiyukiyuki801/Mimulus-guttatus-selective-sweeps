"""Independent-family neutral thresholds; paired genomic-block empirical contrasts.

2kb test-position score thresholds use actual unmasked cell weights. A50kb
maximum threshold is a separate family-level statistic. Neither controls
genomewide FDR or estimates the true prevalence of sweeps.
"""
from pathlib import Path
import json
import math
import numpy as np
import pandas as pd
import resource_helpers as H

R,B=H.ROOT,H.B
GROUPS=['north_anc_node672','north_der_node968','coast_anc_node997',
        'coast_der_node1057','south_anc_node1145_noSCH','south_der_node1194']
BACKGROUNDS=['discoal','slim_structure']
ALPHA=[.01,.05]


def empirical():
    root=Path(H.read(R/'design/contract.json')['original_empirical_root'])
    bound=H.read(R/'design/input_hashes.json')
    pos=root/'results/calibrated_position_scores.tsv';win=root/'results/empirical_scores_and_ranks.tsv'
    for path in [pos,win]:assert H.digest(path)==bound[str(path)],('Empirical source changed',path)
    cols=['pair','target','group_id','chrom','position1','CLR','alpha','assessed_unmasked_cell_bp']
    points=pd.read_csv(pos,sep='\t',usecols=cols)
    key=['group_id','chrom','position1']
    assert points.groupby(key).CLR.nunique().eq(1).all()
    points=points.drop_duplicates(key).rename(columns={'group_id':'group','assessed_unmasked_cell_bp':'weight'})
    windows=pd.read_csv(win,sep='\t',usecols=['pair','target','group_id','chrom','start0','end0','max_CLR'])
    assert not windows.duplicated(['group_id','chrom','start0']).any()
    windows=windows.rename(columns={'group_id':'group','max_CLR':'CLR'});windows['weight']=1.
    return points,windows


def weighted_quantiles(v,w,q):
    order=np.argsort(v,kind='stable');v=np.asarray(v)[order];w=np.asarray(w)[order]
    cum=np.cumsum(w);return v[np.minimum(np.searchsorted(cum,np.asarray(q)*cum[-1],side='left'),len(v)-1)]


def wilson(k,n):
    z=1.959963984540054;p=k/n;d=1+z*z/n
    center=(p+z*z/(2*n))/d;half=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return max(0.,center-half),min(1.,center+half)


def null_data(group,background):
    units=[u for u in H.read(R/'design/units.json') if u['group']==group and u['background']==background]
    assert len(units)==500
    families=[];availability=[]
    for unit in units:
        out=R/'runs'/f'{background}_case_{unit["id"]:05d}';meta=H.read(out/'completion.json')
        availability.append(dict(group=group,background=background,ordinal=unit['ordinal'],family_id=unit['family_id'],
                                 role=unit['role'],eligible=meta['eligible'],reason=meta['reason'],central_SNPs=meta['central_SNPs']))
        if meta['eligible']:
            scan=pd.read_csv(out/'scan.tsv',sep='\t')
            families.append(dict(role=unit['role'],ordinal=unit['ordinal'],values=scan.LR.to_numpy(),
                                 weights=np.asarray(meta['cell_weights'],float),maximum=float(meta['max_CLR'])))
    return families,availability


def group_report(index,backgrounds=BACKGROUNDS,stage='group_report'):
    H.verify();group=GROUPS[index-1];points,windows=empirical()
    out=H.directory(stage,index);out.mkdir(parents=True,exist_ok=True)
    boot_n=H.read(R/'design/contract.json')['bootstrap_replicates']
    thresholds=[];av=[];emp_summary=[];labelled_points=[];labelled_windows=[];boot_arrays={}
    for bg in backgrounds:
        families,available=null_data(group,bg);av+=available
        train=[v for v in families if v['role']=='train'];held=[v for v in families if v['role']=='heldout']
        if len(train)<100 or len(held)<20:
            thresholds.append(dict(group=group,background=bg,state='insufficient_scorable_reference',reference_families=len(train),heldout_families=len(held)))
            continue
        for statistic in ['point','maximum50kb']:
            value=np.concatenate([f['values'] if statistic=='point' else [f['maximum']] for f in train])
            weight=np.concatenate([f['weights'] if statistic=='point' else [1.] for f in train])
            fid=np.concatenate([np.full(len(f['values']) if statistic=='point' else 1,j,int) for j,f in enumerate(train)])
            order=np.argsort(value,kind='stable');sv=value[order];sw=weight[order];sf=fid[order]
            qs=1-np.asarray(ALPHA)
            if statistic=='point':cut=weighted_quantiles(value,weight,qs)
            else:cut=np.quantile(value,qs,method='linear')
            rng=np.random.default_rng(202611202+index*1009+(0 if statistic=='point' else 100000))
            boot=np.empty((boot_n,2))
            for k in range(boot_n):
                drawn=rng.integers(len(train),size=len(train))
                if statistic=='point':
                    multiplicity=np.bincount(drawn,minlength=len(train));cw=np.cumsum(sw*multiplicity[sf])
                    boot[k]=sv[np.minimum(np.searchsorted(cw,qs*cw[-1],side='left'),len(sv)-1)]
                else:boot[k]=np.quantile(value[drawn],qs,method='linear')
            boot_arrays[bg+'__'+statistic]=boot
            ci=np.quantile(boot,[.025,.975],axis=0)
            real=(points if statistic=='point' else windows)
            real=real[real.group==group].copy()
            for j,alpha in enumerate(ALPHA):
                numerator=np.array([np.sum((f['values']>cut[j])*f['weights']) if statistic=='point' else float(f['maximum']>cut[j]) for f in held])
                denominator=np.array([f['weights'].sum() if statistic=='point' else 1. for f in held])
                fpr=float(numerator.sum()/denominator.sum())
                draw=rng.integers(len(held),size=(boot_n,len(held)))
                held_boot=numerator[draw].sum(1)/denominator[draw].sum(1)
                held_ci=np.quantile(held_boot,[.025,.975]);any_exceed=int(np.sum(numerator>0))
                lo,hi=wilson(any_exceed,len(held))
                # Valid for independent bounded family means with fixed weights.
                eps=np.sqrt(np.log(40)*np.sum((denominator/denominator.sum())**2)/2)
                row=dict(group=group,background=bg,statistic=statistic,nominal_FPR=alpha,state='calibrated_conditional',
                         CLR_threshold=float(cut[j]),threshold_CI025=float(ci[0,j]),threshold_CI975=float(ci[1,j]),
                         reference_families=len(train),heldout_families=len(held),heldout_FPR=fpr,
                         heldout_family_bootstrap_CI025=float(held_ci[0]),heldout_family_bootstrap_CI975=float(held_ci[1]),
                         heldout_conservative_CI025=float(max(0,fpr-eps)),heldout_conservative_CI975=float(min(1,fpr+eps)),
                         heldout_families_any_exceedance=any_exceed,family_any_exceedance_Wilson025=lo,family_any_exceedance_Wilson975=hi,
                         eligible_reference_fraction=len(train)/400,eligible_heldout_fraction=len(held)/100,
                         threshold_tail_families_nominal=alpha*len(train),bootstrap_replicates=boot_n)
                thresholds.append(row)
                e=real.copy();e['background']=bg;e['statistic']=statistic;e['nominal_FPR']=alpha;e['CLR_threshold']=cut[j]
                e['above_threshold']=e.CLR>cut[j]
                emp_summary.append(dict(group=group,background=bg,statistic=statistic,nominal_FPR=alpha,
                    N=len(e),above_threshold=int(e.above_threshold.sum()),CLR_threshold=float(cut[j]),
                    weighted_fraction=float(np.average(e.above_threshold,weights=e.weight)),
                    unweighted_fraction=float(e.above_threshold.mean())))
                (labelled_points if statistic=='point' else labelled_windows).append(e)
    pd.DataFrame(thresholds).to_csv(out/'thresholds_and_heldout_FPR.tsv',sep='\t',index=False)
    pd.DataFrame(av).to_csv(out/'null_availability.tsv',sep='\t',index=False)
    pd.DataFrame(emp_summary).to_csv(out/'empirical_signal_summary.tsv',sep='\t',index=False)
    np.savez_compressed(out/'threshold_bootstrap.npz',**boot_arrays)
    if labelled_points:pd.concat(labelled_points,ignore_index=True).to_csv(out/'calibrated_positions.tsv.gz',sep='\t',index=False)
    if labelled_windows:pd.concat(labelled_windows,ignore_index=True).to_csv(out/'calibrated_50kb_windows.tsv.gz',sep='\t',index=False)
    H.write(out/'completion.json',dict(state='complete',group=group,backgrounds=list(backgrounds),scope='Conditional nulls;point score and50kbmaximum separate;notgenomewideFDR',
            threshold_rows=len(thresholds),bootstrap_replicates=boot_n))


def pair_report(index):
    H.verify();pair=['north','coast','south'][index-1]
    anc=next(g for g in GROUPS if g.startswith(pair+'_anc'));der=next(g for g in GROUPS if g.startswith(pair+'_der'))
    ai,di=GROUPS.index(anc)+1,GROUPS.index(der)+1
    ad=H.directory('group_report',ai);dd=H.directory('group_report',di)
    ta=pd.read_csv(ad/'thresholds_and_heldout_FPR.tsv',sep='\t');td=pd.read_csv(dd/'thresholds_and_heldout_FPR.tsv',sep='\t')
    points,windows=empirical();out=H.directory('pair_report',index);out.mkdir(parents=True,exist_ok=True)
    rows=[];boot_n=H.read(R/'design/contract.json')['bootstrap_replicates']
    with np.load(ad/'threshold_bootstrap.npz') as az,np.load(dd/'threshold_bootstrap.npz') as dz:
        for statistic in ['point','maximum50kb']:
            data=points if statistic=='point' else windows
            data=data[data.pair==pair].copy();position='position1' if statistic=='point' else 'start0'
            data['block']=data.chrom+':'+((data[position]-int(statistic=='point'))//1000000).astype(str)
            aa=data[data.group==anc].set_index(['chrom',position]);de=data[data.group==der].set_index(['chrom',position])
            common=aa.index.intersection(de.index).sort_values();aa=aa.loc[common];de=de.loc[common]
            assert len(common) and np.array_equal(aa.weight,de.weight)
            score=np.column_stack([aa.CLR.to_numpy(),de.CLR.to_numpy()]);weight=aa.weight.to_numpy(float)
            blocks=sorted(aa.block.unique());mapping={b:j for j,b in enumerate(blocks)}
            bi=aa.block.map(mapping).to_numpy();block_weight=np.bincount(bi,weights=weight,minlength=len(blocks))
            bychr={c:[j for j,b in enumerate(blocks) if b.split(':')[0]==c] for c in aa.reset_index().chrom.unique()}
            for bg in BACKGROUNDS:
                key=bg+'__'+statistic
                if key not in az.files or key not in dz.files:continue
                a_boot,d_boot=az[key],dz[key]
                for j,alpha in enumerate(ALPHA):
                    av=ta[(ta.background==bg)&(ta.statistic==statistic)&(ta.nominal_FPR==alpha)].iloc[0]
                    dv=td[(td.background==bg)&(td.statistic==statistic)&(td.nominal_FPR==alpha)].iloc[0]
                    cuts=np.asarray([av.CLR_threshold,dv.CLR_threshold]);call=score>cuts
                    rate=(call*weight[:,None]).sum(0)/weight.sum()
                    rng=np.random.default_rng(202611203+index*1009+j*100000+(0 if statistic=='point' else 50000))
                    draws=np.empty((boot_n,4))
                    for k in range(boot_n):
                        simulated_cuts=np.asarray([a_boot[k,j],d_boot[k,j]])
                        cc=score>simulated_cuts
                        sums=[np.bincount(bi,weights=cc[:,q]*weight,minlength=len(blocks)) for q in [0,1]]
                        chosen=np.concatenate([rng.choice(v,len(v),replace=True) for v in bychr.values()])
                        den=block_weight[chosen].sum();a=sums[0][chosen].sum()/den;d=sums[1][chosen].sum()/den
                        draws[k]=[a,d,d-a,d/a if a>0 else np.nan]
                    ci=np.nanquantile(draws,[.025,.975],axis=0)
                    corrected=np.quantile(draws[:,2],[.05/6,1-.05/6])
                    rows.append(dict(pair=pair,background=bg,statistic=statistic,nominal_FPR=alpha,
                        paired_units=len(common),genomic_blocks=len(blocks),anc_threshold=cuts[0],der_threshold=cuts[1],
                        anc_fraction=rate[0],der_fraction=rate[1],derived_minus_ancestral=rate[1]-rate[0],
                        derived_over_ancestral=rate[1]/rate[0] if rate[0]>0 else None,
                        anc_fraction_CI025=ci[0,0],anc_fraction_CI975=ci[1,0],der_fraction_CI025=ci[0,1],der_fraction_CI975=ci[1,1],
                        difference_CI025=ci[0,2],difference_CI975=ci[1,2],ratio_CI025=ci[0,3],ratio_CI975=ci[1,3],
                        ratio_undefined_bootstraps=int(np.isnan(draws[:,3]).sum()),
                        difference_Bonferroni3_CI025=corrected[0],difference_Bonferroni3_CI975=corrected[1],
                        bootstrap_replicates=boot_n,interpretation='Conditionalhard-sweep-like signal;nottrueprevalence,genomeFDRorhard/softorigin'))
    pd.DataFrame(rows).to_csv(out/'derived_ancestral_comparison.tsv',sep='\t',index=False)
    H.write(out/'completion.json',dict(state='complete',pair=pair,comparisons=len(rows),
        uncertainty='Neutral-family threshold resampling plus paired1Mb genomic blocks stratified by chromosome; no claim of independent gridpoints'))
