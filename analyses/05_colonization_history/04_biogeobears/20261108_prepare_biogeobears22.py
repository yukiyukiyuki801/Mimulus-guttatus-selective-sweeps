#!/usr/bin/env python3
"""Prepare the existing four-region analysis on the frozen 22-clade dated tree."""
from pathlib import Path
from Bio import Phylo
import csv, json, hashlib, shutil

BASE = Path(__file__).resolve().parent.parent
ROOT = BASE / 'herodotools/biogeobears_22tips_dated_AD_20261108'
OLD = BASE / 'herodotools/biogeobears_23tips_AD_single_region_20261027'
DATED = BASE / 'phylogeny_dating/iqtree_genes_calibrated_20261107'
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
read = lambda p: list(csv.DictReader(p.open(), delimiter='\t'))

def table(path, rows):
    with path.open('w') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader(); w.writerows(rows)

def main():
    for d in ['software', 'design', 'results', 'logs']:
        (ROOT/d).mkdir(parents=True, exist_ok=True)
    source = DATED/'figures/03_dated_tree_22_clades_outgroups_25_lineages_Ma.nwk'
    tree = Phylo.read(source, 'newick')
    for tip in ['TILINGII', 'MINOR', 'CAESPITOSA']:
        tree.prune(tip)
    tree.root.branch_length = None
    tips = {n.name for n in tree.get_terminals()}
    assert len(tips) == 22 and 'S_node666' not in tips
    old = Phylo.read(OLD/'inputs/tree.nwk', 'newick'); old.prune('S_node666')
    old.root.branch_length = None
    groups = lambda t: {frozenset(x.name for x in n.get_terminals()) for n in t.get_nonterminals()}
    assert groups(tree) == groups(old), 'Retained topologies differ; stop for review'
    member = {x['group']: set(x['members'].split(',')) for x in read(DATED/'figures/03_dated_tree_22_clades_outgroups_clade_memberships.tsv')}
    age_rows = read(DATED/'results/all_node_ages.tsv')
    ages = {frozenset(x['members'].split(',')): x for x in age_rows}
    depths = tree.depths(); height = max(depths[n] for n in tree.get_terminals())
    assert abs(height - float(next(x for x in age_rows if x['parameter']=='t_n136')['posterior_median_Ma'])) < 1e-10
    nodeinfo = []
    for n in tree.find_clades(order='preorder'):
        members = set().union(*(member[x.name] for x in n.get_terminals()))
        if n.is_terminal():
            param = ''; lo = hi = 0.0
        else:
            a = ages[frozenset(members)]; n.name = a['parameter']; param = n.name
            lo, hi = float(a['equal_tail_025_Ma']), float(a['equal_tail_975_Ma'])
            assert abs(height-depths[n]-float(a['posterior_median_Ma'])) < 1e-9
        nodeinfo.append(dict(node_label=n.name, type='tip' if n.is_terminal() else 'internal',
            posterior_parameter=param, median_age_Ma=height-depths[n], lower_025_Ma=lo,
            upper_975_Ma=hi, descendant_clades=','.join(sorted(x.name for x in n.get_terminals())),
            dated_samples=len(members)))
    table(ROOT/'design/dated_node_mapping.tsv', nodeinfo)
    original_ranges = read(OLD/'inputs/tip_ranges.tsv')
    # The first column has an empty header in the existing PHYLIP-style table.
    first = list(original_ranges[0])[0]
    ranges = [x for x in original_ranges if x[first] in tips]
    assert len(ranges)==22 and all(sum(int(x[a]) for a in 'ABCD')==1 for x in ranges)
    audit = [x for x in read(OLD/'inputs/tip_region_assignments_review.tsv') if x['lineage'] in tips]
    assert len(audit)==22
    ratios = []
    def branches(t):
        return {frozenset(x.name for x in n.get_terminals()):n.branch_length for n in t.find_clades() if n is not t.root}
    newbr, oldbr = branches(tree), branches(old)
    ratios = [newbr[k]/oldbr[k] for k in newbr]
    assert max(ratios)-min(ratios) > .1, 'Unexpected uniform branch rescaling'
    def render(n):
        body = n.name if n.is_terminal() else '('+','.join(render(c) for c in n.clades)+')'+n.name
        if n is not tree.root:
            assert n.branch_length > 0
            body += ':'+format(n.branch_length, '.12g')
        return body
    text = render(tree.root)+';\n'
    for max_range in [2,1]:
        out = ROOT/f'max{max_range}'; inp = out/'inputs'
        inp.mkdir(parents=True, exist_ok=True)
        for name in ['region_cells.tsv','original_ENM_region_occupation.tsv','five_small_lineages_spatial_assignment.tsv','four_evoregions.txt','coding_mode.txt']:
            shutil.copy2(OLD/'inputs'/name, inp/name)
        (inp/'tree.nwk').write_text(text)
        (inp/'max_range_size.txt').write_text(str(max_range)+'\n')
        table(inp/'tip_ranges.tsv', ranges); table(inp/'tip_region_assignments_review.tsv', audit)
        (inp/'geography.data').write_text('22\t4\t(A B C D)\n'+'\n'.join(x[first]+'\t'+''.join(x[a] for a in 'ABCD') for x in ranges)+'\n')
        for name in ['runs','figures','logs','bsm_100']:
            (out/name).mkdir(exist_ok=True)
    sources = {}
    for name in ['894_run_biogeobears_six_models_max2.R','895_summarize_plot_biogeobears_six_models_max2.R','901_run_bsm_four_evoregions.R','906_max1_cladogenesis_reference_kernel.R']:
        src=BASE/'scripts'/name
        (ROOT/'software'/('source_'+name)).write_bytes(src.read_bytes()); sources[str(src.relative_to(BASE))] = sha(src)
    fit=(BASE/'scripts/894_run_biogeobears_six_models_max2.R').read_text()
    fit=fit.replace('Ntip(tr)==23L','Ntip(tr)==22L').replace('20261027L+match(model,models)*10L+start','20261108L+max_range*100L+match(model,models)*10L+start')
    fit=fit.replace('# Rates are per unit of the existing relative Grafen tree; retain package bounds.', '# Rates are per million years on the frozen posterior-median tree; retain package bounds.')
    (ROOT/'software/fit.R').write_text(fit)
    (ROOT/'software/R_environment.sh').write_bytes((OLD/'r_runtime_env.sh').read_bytes())
    contract = dict(date='2026-11-08', source_tree=str(source.relative_to(BASE)), source_sha256=sha(source),
        tree='Fixed topology; posterior-median branch durations in Ma; no root stem',
        n_tips=22, excluded='S_node666', outgroups_excluded_from_biogeography=['TILINGII','MINOR','CAESPITOSA','Porch'],
        height_Ma=height, retained_topology_exactly_matches_pruned_previous_biogeography=True,
        old_vs_new_branch_duration_ratio_range=[min(ratios),max(ratios)], refit_required=True,
        areas=list('ABCD'), observation='Existing single representative region per tip, unchanged for retained tips',
        n_map_cells=1943, models=['DEC','DECJ','DIVALIKE','DIVALIKEJ','BAYAREALIKE','BAYAREALIKEJ'],
        starts_per_model=3, ancestral_max_ranges=[2,1], stochastic_maps_per_selected_model=100,
        old_results_preserved=True, source_scripts=sources,
        interpretation='Conditional biogeography on one median gene-MRCA tree; no dating-uncertainty integration or direct demographic-founder inference')
    (ROOT/'design/contract.json').write_text(json.dumps(contract,indent=2)+'\n')
    (ROOT/'design/input_hashes.json').write_text(json.dumps({str(p.relative_to(ROOT)):sha(p) for p in ROOT.glob('max*/inputs/*')},indent=2)+'\n')
    (ROOT/'design/figure_contract.json').write_text(json.dumps(dict(question='Ancestral A-D ranges on the retained 22-clade dated tree',
        archetype='Asymmetric mixed-modality figure',backend='R',panels={'tree':'Conditional joint-range probabilities and age axis','map':'Unchanged geographic meaning of A-D'},
        source='Adapt existing tree/pies/map and BSM scripts',uncertainty='Pies: joint-state likelihood probabilities; mapping: mean and SD over 100 conditional histories; dates: posterior medians with separate interval table',
        exports=['PDF','SVG','PNG','TIFF'],minimum_glyph_pt=5,alignment='Base-R device-measured panel rectangles; tree/map shared edges; narrower map intentional',
        raw_data='22 tip-region observations; all original1943 map cells retained',figures_preserved='Original 23-tip results remain historical'),indent=2)+'\n')
    print(json.dumps(contract,indent=2))

if __name__=='__main__': main()
