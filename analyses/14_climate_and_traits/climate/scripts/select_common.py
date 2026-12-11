#!/usr/bin/env python3
"""Choose ONE MaxEnt setting for all refugia sets (user: identical pipeline for North, South and merged).
Inputs: refugia/<set>[_nothin]_tuning_grid.tsv (random 10-fold CV). A setting = occurrence thinning x buffer x predictors x feature
classes x regularization. Keep settings with OR10 <= 0.20 in every set; choose the highest mean continuous Boyce across sets, then the
highest mean AUC (AUC compared only as a tie-breaker because it rises with background extent). Writes refugia/common_setting.tsv and
refugia/common_setting_candidates.tsv (top 20, all sets side by side)."""
import pandas as pd, os, glob
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'refugia'); rows = []
for f in [g for g in glob.glob(f'{R}/*_tuning_grid.tsv') if '_nothin_' not in g and 'merged' not in g]:   # thinned occurrences only (user)
    t = pd.read_csv(f, sep='\t'); t['thin'] = 'none' if '_nothin_' in f else 'cell'; rows.append(t)
T = pd.concat(rows); key = ['thin', 'buffer_km', 'predictors', 'fc', 'rm']
W = T.pivot_table(index=key, columns='set', values=['auc', 'or10', 'boyce'])
W = W.dropna(); W = W[(W['or10'] <= 0.2).all(axis=1)]
W['mean_boyce'] = W['boyce'].mean(axis=1); W['mean_auc'] = W['auc'].mean(axis=1)
W = W.sort_values(['mean_boyce', 'mean_auc'], ascending=False)
W.head(20).round(3).to_csv(f'{R}/common_setting_candidates.tsv', sep='\t')
best = W.index[0]; pd.DataFrame([dict(zip(key, best))]).to_csv(f'{R}/common_setting.tsv', sep='\t', index=False)
pd.set_option('display.width', 220); print(W.head(10).round(3).to_string()); print('chosen:', dict(zip(key, best)))
