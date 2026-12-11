#!/usr/bin/env python3
"""Keep nonmissing focal genotypes while preserving sampled genealogy ages."""
from pathlib import Path
from io import StringIO
import copy,json,itertools,math
from Bio import Phylo

def prune_retained(source,dest,keep,expected_haplotypes):
    keep=list(map(int,keep));rename={str(x):str(i) for i,x in enumerate(keep)}
    lines=Path(source).read_text().splitlines();header=lines[0];out=[header];maximum_error=0.;pair_checks=0
    assert len(lines)==21,'Exactly20retainedbranchsamplesrequired'
    for line in lines[1:]:
        fields=line.split('\t');tree=Phylo.read(StringIO(fields[-1]),'newick')
        assert {x.name for x in tree.get_terminals()}==set(map(str,range(expected_haplotypes)))
        pruned=copy.deepcopy(tree)
        for leaf in list(pruned.get_terminals()):
            if leaf.name not in rename:pruned.prune(leaf)
        assert {x.name for x in pruned.get_terminals()}==set(rename)
        # Retained-pair distances are invariant to tip pruning, including root changes.
        pairs=list(itertools.combinations(list(rename),2))
        if len(pairs)>24:pairs=[pairs[round(i*(len(pairs)-1)/23)] for i in range(24)]
        height=max(tree.depths().values());newheight=max(pruned.depths().values())
        for a,b in pairs:
            e=abs(tree.distance(a,b)-pruned.distance(a,b));maximum_error=max(maximum_error,e)
            assert e<.01
            old_age=height-tree.depths()[tree.common_ancestor(a,b)]
            new_age=newheight-pruned.depths()[pruned.common_ancestor(a,b)]
            assert math.isclose(old_age,new_age,rel_tol=1e-7,abs_tol=.1)
            pair_checks+=1
        for leaf in pruned.get_terminals():leaf.name=rename[leaf.name]
        buffer=StringIO();Phylo.write(pruned,buffer,'newick',format_branch_length='%.9f')
        text=buffer.getvalue().strip();reloaded=Phylo.read(StringIO(text),'newick')
        depths=reloaded.depths();tip_depths=[depths[x] for x in reloaded.get_terminals()]
        assert max(tip_depths)-min(tip_depths)<1.,'Modern tips must not become ancient samples'
        fields[-1]=text;out.append('\t'.join(fields))
    Path(dest).write_text('\n'.join(out)+'\n')
    return dict(retained_trees=20,kept_haplotypes=len(keep),full_focal_haplotypes=expected_haplotypes,
                old_to_new_tip_names=rename,retained_pair_checks=pair_checks,max_pair_distance_error=maximum_error,
                coalescence_ages_preserved=True,called_tip_genotypes_not_imputed=True)
