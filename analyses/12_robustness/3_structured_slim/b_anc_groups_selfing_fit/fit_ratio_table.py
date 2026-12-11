"""simulated / real ratios for the old diPloSHIC training model (discoal one-population) and the chosen structured
SLiM model, on the same statistics (metrics.full_metrics) and the same real fitting contexts (results/empirical_metrics.tsv, role fit).
discoal: results/discoal_neutral/<group>/rep_*.json (recorded diPloSHIC neutral replays, donor masks/missingness, this pipeline's
metrics). H12 for discoal comes from the earlier H0 replay (true phase); H12 for SLiM uses Beagle-phased output (as for real data)."""
import json, glob, numpy as np, pandas as pd
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/neutral_structure_selfing_fit_20261118'
E_ = pd.read_csv(f'{R}/results/empirical_metrics.tsv', sep='\t'); S = pd.read_csv(f'{R}/results/simulation_metrics.tsv', sep='\t')
C = pd.read_csv(f'{R}/continuation_20261119/results/chosen_backgrounds.tsv', sep='\t')
H0 = pd.read_csv('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/results/H0_neutral_adequacy.tsv', sep='\t')
st = ['pi', 'heterozygosity', 'Fis', 'LD_0_5000', 'within_Fst', 'G12', 'pair_identity']
rows = []
for g, v in zip(C.group, C.chosen_variant):
    re = E_[(E_.group == g) & (E_.role == 'fit')][st + ['H12_mean']].mean()
    si = S[(S.variant == v) & (S.role == 'fit')][st + ['H12_mean']].mean()
    D = pd.DataFrame([json.load(open(f)) for f in glob.glob(f'{R}/results/discoal_neutral/{g}/rep_*.json')])
    for s in st + ['H12_mean']:
        rows.append(dict(group=g, model='structured SLiM (chosen)', stat=s, real=re[s], sim=si[s], ratio=si[s] / re[s]))
        if s in D:
            rows.append(dict(group=g, model='discoal single-population (diPloSHIC training)', stat=s, real=re[s], sim=D[s].mean(), ratio=D[s].mean() / re[s], n_sim=len(D)))
    x = H0[(H0.group == g) & (H0.sim == 'discoal_replay') & (H0.stat == 'H12')]
    if len(x): rows.append(dict(group=g, model='discoal single-population (diPloSHIC training)', stat='H12_mean', real=re['H12_mean'], sim=x.sim_mean.iloc[0] * re['H12_mean'] / x.real_mean.iloc[0], ratio=x.sim_mean.iloc[0] / x.real_mean.iloc[0]))
T = pd.DataFrame(rows); T.to_csv(f'{R}/results/fit_ratio_discoal_vs_structured.tsv', sep='\t', index=False)
print(T.pivot_table(index=['model', 'stat'], columns='group', values='ratio').round(2).to_string())
