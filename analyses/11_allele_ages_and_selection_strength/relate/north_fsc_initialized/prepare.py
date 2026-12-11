from pathlib import Path
import collections,csv,hashlib,json,shutil
import numpy as np
R=Path(__file__).resolve().parents[1];B=R.parents[1]
OLD=B/'selection_scans/relate_north_current_windows_20261107'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def main():
    assert not (R/'design/source_hashes.json').exists(),'Prepared run frozen; resume controller'
    c=json.loads((OLD/'design/contract.json').read_text())
    write(R/'inputs/legacy_contract.json',c)
    for name in ['chromosomes.json','windows.json','windows.tsv']:shutil.copyfile(OLD/'design'/name,R/'design'/name)
    for name in ['candidate_mutation_ages.tsv','fst_shared_marker_sampling_audit.json']:shutil.copyfile(OLD/'results'/name,R/'inputs'/('legacy_'+name))
    bindings=[]
    for q in json.loads((OLD/'design/chromosomes.json').read_text()):
        src=OLD/'inputs'/q['chrom'];(R/'inputs'/q['chrom']).symlink_to(src)
        for name in ['north.haps','north.sample','north.map','north.dist','completion.json','ancestral_mask_completion.json']:
            p=src/name;assert p.is_file();bindings.append(dict(path=str(p),bytes=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns))
    write(R/'inputs/native_input_bindings.json',bindings)
    rows=list(csv.DictReader((OLD/'results/candidate_mutation_ages.tsv').open(),delimiter='\t'))
    grouped=collections.defaultdict(list)
    for x in rows:grouped[(x['chrom'],int(x['position1']),x['ancestral_proxy'],x['dated_derived_base'])].append(x)
    cases=[];blocks={}
    for key,observations in sorted(grouped.items()):
        chrom,pos,ancestor,derived=key;block=(pos-1)//1000000;bp=OLD/'inputs'/chrom/f'block_{block:03d}.npz'
        # Load only the current block to bound preparation memory.
        if blocks.get('key')!=(chrom,block):
            with np.load(bp) as z:blocks=dict(key=(chrom,block),positions=z['positions'],haplotypes=z['haplotypes'])
        j=int(np.searchsorted(blocks['positions'],pos-1));assert blocks['positions'][j]==pos-1
        h=blocks['haplotypes'][j];assert len(h)==92 and set(h.tolist())=={0,1}
        cases.append(dict(id=len(cases)+1,chrom=chrom,position1=pos,ancestral_base=ancestor,derived_base=derived,carriers=np.flatnonzero(h==1).tolist(),expected_sites=''.join(derived if a else ancestor for a in h),observation_indices=[rows.index(x) for x in observations]))
    write(R/'design/cases.json',cases)
    # Reproduce the exact historical conversion: two mean single-clade root
    # diploid Ne values -> one pooled starting haploid size.
    roots=[]
    for suffix in ['anc_node672','der_node968']:
        p=B/f'selection_scans/diploshic_single_cnn_s001_20261101/groups/north_{suffix}/production/design/background.json'
        roots.append(json.loads(p.read_text())['history']['moments_root_diploid_Ne'])
    assert np.isclose(2*np.mean(roots),c['initial_haploid_N'],atol=1e-8,rtol=0)
    c.update(authority='User8November: copy prior pooled moments-initialized Relate workflow, replace Ne from FSC; no two-population model or IICR conversion',initial_N_scope='FSC NROOT is haploid gene-copy size, so use directly as scalar -N; after that Relate re-estimates its own pooled history exactly as before',initial_haploid_N=None,no_two_population_Relate=True,no_external_migration_or_size_epoch_input=True,no_IICR_or_CTMC_conversion=True,FSC_gate='Wait for corrected North FSC original_fit_completion.json; freeze its selected joint MLE NROOT and TSPLIT; no need to wait for FSC bootstraps',same_input_phase_map_masks=True,same_seed_recipe=True,marker_change='None: exact frozen FST and iSAFE markers retained, including prior missing dates; sample each distinct mutation once and share its date across observations',unique_marker_cases=len(cases),legacy_marker_observations=len(rows),comparison='Factorial old/new dates versus old/FSC split cutoffs, on same-marker intersection plus explicit missingness; support cutoffs unchanged',interpretation='Starting-Ne and resulting full native workflow sensitivity; not a forced-FSC-history or direct migration-model test')
    write(R/'design/contract.json',c)
    write(R/'results/preparation.json',dict(state='complete',windows=1213,marker_observations=len(rows),unique_mutations=len(cases),old_starting_haploid_N=2*float(np.mean(roots)),same_haplotypes_phasing_mask_map=True,FSC_demography_not_imposed=True))
    print((R/'results/preparation.json').read_text())
if __name__=='__main__':main()
