import numpy as np

def resolve_coordinate(records,order):
    """Deterministic variant precedence; never double-count an all-sites base."""
    variants={};invariants={}
    for r in records:
        if r.REF not in 'ACGT' or len(r.REF)!=1 or len(r.ALT)>1 or any(t not in 'ACGT' or len(t)!=1 for t in r.ALT):
            return None,'excluded_non_biallelic_coordinate'
        g=np.asarray(r.genotypes,dtype=np.int8)[order,:2].copy();g[(g<0).any(1)]=-1;g.sort(axis=1)
        assert (g<=1).all()
        (variants if r.ALT else invariants)[(r.REF,tuple(r.ALT),g.tobytes())]=g
    chosen=variants if variants else invariants
    if len(chosen)!=1:return None,'excluded_conflicting_variants' if variants else 'excluded_conflicting_invariants'
    if variants and invariants:reason='variant_precedes_invariant'
    elif len(records)>1:reason='identical_duplicates_collapsed'
    else:reason='unique_record'
    return next(iter(chosen.values())),reason
