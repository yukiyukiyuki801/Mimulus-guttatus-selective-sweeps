"""Same empirical SF2 observation/scan under two separately labelled nulls.

A: new native discoal neutral550kb under frozen original CNN Ne(t).
B: reuse selected structured SLiM NEUTRAL sequences; if observation waits on
selected branches, complete only the already accepted neutral genealogy with
the source sampler/overlay. Never run or restart a SLiM forward simulation.
"""
from pathlib import Path
import json
import os
import shutil
import subprocess
import time
import numpy as np
import pandas as pd
import resource_helpers as H
from spectrum_projection import spectrum_for

R,B=H.ROOT,H.B


def b_latent(unit,out):
    source=Path(unit['structured_path'])
    existing=source/'genotypes_full.npz'
    status=source/'status.json'
    safe_existing=existing.exists() and ((status.exists() and H.read(status).get('state')=='complete') or (source/'sampled_biological_ancestry.trees').exists())
    if safe_existing:
        with np.load(existing) as z:
            return z['positions'].copy(),z['genotypes'].copy(),'existing_genotypes'
    cache=out/'neutral_genotypes.npz'
    if cache.exists():
        with np.load(cache) as z:return z['positions'],z['genotypes'],'reused_accepted_neutral_postprocessing'
    assert (source/'forward_complete.json').exists() and (source/'termination.txt').read_text().strip()=='accepted'
    snapshot=out/'accepted_neutral_snapshot.trees'
    if not snapshot.exists():
        try:shutil.copy2(source/'accepted.trees',snapshot)
        except FileNotFoundError:
            if existing.exists():
                with np.load(existing) as z:return z['positions'].copy(),z['genotypes'].copy(),'existing_genotypes'
            raise
    import tskit,pyslim,msprime
    cfg=H.read(unit['structured_frozen'])['config'];seed=unit['structured_seed']
    ts=tskit.load(snapshot);alive=pyslim.individuals_alive_at(ts,0)
    nodes=[None]*len(cfg['sample_names']);rng=np.random.default_rng(seed+31)
    for j,s in enumerate(cfg['sampling']):
        available=[int(k) for k in alive if ts.individual(int(k)).metadata['subpopulation']==100+j]
        for idx,k in zip(s['sample_indices'],rng.choice(available,s['n_samples'],replace=False)):
            nodes[idx]=list(ts.individual(int(k)).nodes)
    assert all(v is not None for v in nodes)
    ts=ts.simplify([v for x in nodes for v in x],keep_input_roots=True)
    if any(tree.num_roots>1 for tree in ts.trees()):
        ts=pyslim.recapitate(ts,ancestral_Ne=cfg['root_scaled'],recombination_rate=unit['r']*cfg['Q'],
                            random_seed=seed+1,model=msprime.StandardCoalescent())
    assert all(tree.num_roots==1 for tree in ts.trees())
    tables=ts.dump_tables();tables.nodes.time*=cfg['Q'];tables.mutations.time*=cfg['Q'];tables.time_units='generations'
    biological=tables.tree_sequence();position=unit['structured_position']
    bounds=sorted(set([0,position,position+1,550000]))
    # Preserve the source neutral observer's single marker-coordinate exclusion.
    rates=msprime.RateMap(position=bounds,rate=[0. if a==position else unit['mu'] for a in bounds[:-1]])
    mutated=msprime.sim_mutations(biological,rate=rates,model=msprime.BinaryMutationModel(),keep=False,random_seed=seed+2)
    positions=mutated.tables.sites.position.astype(np.int64)
    genotypes=mutated.genotype_matrix().astype(np.int8).reshape(len(positions),len(cfg['sample_names']),2)
    tmp=out/'neutral_genotypes.tmp.npz';np.savez_compressed(tmp,positions=positions,genotypes=genotypes);tmp.replace(cache)
    H.write(out/'neutral_postprocessing_QA.json',dict(source=str(snapshot),source_parameters=unit['structured_parameters'],
            seed=seed,neutral=True,source_sampler_reproduced=True,new_forward_simulation=False,Q=cfg['Q']))
    snapshot.unlink(missing_ok=True)
    return positions,genotypes,'completed_existing_accepted_neutral_genealogy'


def a_latent(unit,out):
    cache=out/'neutral_genotypes.npz'
    if cache.exists():
        with np.load(cache) as z:return z['positions'],z['genotypes'],'cached_native_discoal'
    config=H.read(R/f'inputs/configs/{unit["group"]}.json')
    simulator=H.module('sf2_discoal_builder',Path(config['original_root'])/'software/873_diploshic_improvement_simulations.py')
    simulator.L=550000
    history=config['contract']['background']['history'];n=unit['n_diploids']
    cmd=simulator.command(history,n,550000,unit['mu'],unit['r'],0.,0.,.5,0.,0.)
    stem=out/'native_neutral';metadata=stem.with_suffix('.json')
    result=H.read(metadata) if metadata.exists() else {}
    if not (result.get('state')=='complete' and stem.with_suffix('.ms').exists()):
        result=simulator.execute(cmd,stem,unit['discoal_seed'],int(os.environ.get('CH4_NATIVE_SECONDS','42600')))
    if result['state']!='complete':
        raise RuntimeError('time_budget' if result['state']=='time_budget' else 'native neutral error: '+json.dumps(result))
    # Load the pinned standalone diPloSHIC coordinate converter without
    # importing its unrelated TensorFlow-dependent package into this runtime.
    converter=H.module('sf2_native_ms_tools',R/'software/diploshic_msTools.py')
    body=stem.with_suffix('.ms').read_text().split('//',1)[1].strip().splitlines()
    snps=int(body[0].split(':')[1])
    if snps:
        coordinates=list(map(float,body[1].split()[1:]))
        pos=np.asarray(converter.msPositionsToIntegerPositions(coordinates,550000),np.int32)-1
        hap=np.asarray([np.frombuffer(x.strip().encode(),np.uint8)-48 for x in body[2:] if x.strip()],np.int8).T
        assert hap.shape==(snps,2*n)
    else:pos=np.empty(0,np.int32);hap=np.empty((0,2*n),np.int8)
    genotype=hap.reshape(len(pos),n,2)
    tmp=out/'neutral_genotypes.tmp.npz';np.savez_compressed(tmp,positions=pos,genotypes=genotype);tmp.replace(cache)
    stem.with_suffix('.ms').unlink(missing_ok=True)
    return pos,genotype,'new_native_discoal_neutral'


def observation(pos,gt,mask,patterns,ndip,seed):
    """Copy the native80%-called observation rule, using frozen template tiles."""
    assert gt.shape==(len(pos),ndip,2) and np.all((gt>=0)&(gt<=1))
    assert len(mask)==550000 and np.all((pos>=0)&(pos<550000)) and np.all(np.diff(pos)>0)
    keep=mask[pos];pos,gt=pos[keep],gt[keep]
    missing=np.zeros((len(pos),ndip),bool);weights=np.uint64(1)<<np.arange(ndip,dtype=np.uint64)
    empty=[]
    for j in range(11):
        selected=np.flatnonzero((pos>=j*50000)&(pos<(j+1)*50000));ii=np.flatnonzero(patterns['tile']==j)
        if not len(selected):continue
        if not len(ii):
            missing[selected]=True;empty.append(j);continue
        p=patterns['counts'][ii].astype(float);p/=p.sum()
        rng=np.random.default_rng(seed+j*100003)
        bits=patterns['bits'][rng.choice(ii,len(selected),replace=True,p=p)].astype(np.uint64)
        missing[selected]=(bits[:,None]&weights[None,:])>0
    valid=~missing;called=2*valid.sum(1);alt=np.where(valid[:,:,None],gt,0).sum((1,2))
    keep=(called>=2*int(np.ceil(.8*ndip)))&(alt>0)&(alt<called)
    positions=pos[keep]+1;calls=called[keep];minor=np.minimum(alt[keep],calls-alt[keep])
    return positions,minor,calls,dict(unobserved_tiles=empty,masked_SNPs=len(gt),retained_SNPs=len(positions),
                                     minimum_complete_diploids=int(np.ceil(.8*ndip)),no_reference_fill=True)


def unit_run(unit):
    out=R/'runs'/f'{unit["background"]}_case_{unit["id"]:05d}';out.mkdir(parents=True,exist_ok=True)
    if (out/'completion.json').exists():return
    started=time.time();prepared=out/'input_complete.json'
    if prepared.exists():
        summary=H.read(prepared)
    else:
        if unit['background']=='discoal':pos,gt,origin=a_latent(unit,out)
        else:
            pos,gt,origin=b_latent(unit,out)
            gt=gt[:,unit['structured_to_empirical_order'],:]
        bound=H.read(R/'design/input_hashes.json')
        assert H.digest(unit['template'])==bound[unit['template']],('Template changed',unit['template'])
        with np.load(unit['template']) as z:
            mask=np.unpackbits(z['mask_packed'])[:550000].astype(bool)
            grid=z['grid'];cell_weights=z['cell_weights'];target=unit['target']
            patterns=dict(tile=z[target+'_tile'],bits=z[target+'_bits'],counts=z[target+'_counts'])
        p,x,n,audit=observation(pos,gt,mask,patterns,unit['n_diploids'],unit['missingness_seed'])
        central=int(np.sum((p>250000)&(p<=300000)))
        reason='' if central>=20 and len(p)>20 else 'insufficient_retained_SNPs'
        if not reason and not(p.min()<=grid.min() and p.max()>=grid.max()):reason='unbracketed_test_grid'
        summary=dict(unit_id=unit['id'],background=unit['background'],group=unit['group'],pair=unit['pair'],target=unit['target'],
                     family_id=unit['family_id'],ordinal=unit['ordinal'],role=unit['role'],eligible=not bool(reason),reason=reason,
                     central_SNPs=central,context_SNPs=len(p),central_unmasked_bp=int(mask[250000:300000].sum()),
                     grid_points=len(grid),mu=unit['mu'],r=unit['r'],latent_source=origin,observation=audit,
                     context=unit['context'],grid=grid.tolist(),cell_weights=cell_weights.tolist())
        if summary['eligible']:
            with (out/'input.sf2').open('w') as handle:
                handle.write('position\tx\tn\tfolded\n')
                for a,b,c in zip(p,x,n):handle.write(f'{int(a)}\t{int(b)}\t{int(c)}\t1\n')
            (out/'grid.txt').write_text(''.join(f'{int(v)}\n' for v in grid))
            summary['maximum_called_haploid_n']=int(n.max())
        H.write(prepared,summary)
    if summary['eligible']:
        spectrum=spectrum_for(unit['group'],summary['maximum_called_haploid_n'])
        cmd=[str(B/'tools/SweepFinder2/SweepFinder2'),'-lu',str(out/'grid.txt'),str(out/'input.sf2'),str(spectrum),str(out/'scan.tsv')]
        with (out/'sf2.log').open('w') as log:
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True,
                           timeout=int(os.environ.get('CH4_NATIVE_SECONDS','42600')))
        scan=pd.read_csv(out/'scan.tsv',sep='\t')
        assert len(scan)==len(summary['grid']) and np.isfinite(scan.LR).all()
        assert np.array_equal(np.rint(scan.location).astype(int),summary['grid'])
        best=scan.loc[scan.LR.idxmax()]
        summary.update(max_CLR=float(best.LR),peak_position1=int(round(best.location)),alpha_at_peak=float(best.alpha))
    else:summary.update(max_CLR=None,peak_position1=None,alpha_at_peak=None)
    summary.update(state='complete',seconds=time.time()-started)
    H.write(out/'completion.json',summary)
    for name in ['neutral_genotypes.npz','input.sf2']:(out/name).unlink(missing_ok=True)


def batch(i):
    H.verify();case=H.read(R/'design/cases.json')[i-1];units=H.read(R/'design/units.json')
    for idx in case['unit_ids']:unit_run(units[idx-1])
    out=H.directory('worker',i);out.mkdir(parents=True,exist_ok=True)
    H.write(out/'completion.json',dict(state='complete',background=case['background'],unit_ids=case['unit_ids']))
