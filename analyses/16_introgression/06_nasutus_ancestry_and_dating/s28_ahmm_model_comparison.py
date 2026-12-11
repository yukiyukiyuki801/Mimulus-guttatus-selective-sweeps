"""s28 (24 Nov 2026): compare ancestry_HMM 1-, 2- and 3-pulse nasutus -> South guttatus models.
For each set and model: main-fit optimum (stdout 'optimum'), main-fit log-likelihood = best lnl printed in the main search block of
stderr (before 'bootstrap no: 0'; golden-section for 1 pulse = max of 'lnl low/high' columns, Nelder-Mead = max 'vertex ... lnl'),
and bootstrap 2.5/50/97.5% quantiles of each pulse time (stdout 'bootstrap' blocks). k = free parameters: 1 pulse 1 (time),
2 pulses 3 (2 times + 1 split of the nasutus proportion), 3 pulses 5. AIC = 2k - 2 lnL; LRT for 1 vs 2 and 2 vs 3 (df 2).
Note ancestry_HMM prints lnl with 6 significant digits by default (resolution ~1e2-1e3 at these magnitudes)."""
import re, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import chi2
D = Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113')
K = {'pulse1': 1, 'pulse2': 3, 'pulse3': 5}; rows = []
def blocks(txt):
    out = []; cur = None
    for l in txt.splitlines():
        if l.startswith('optimum') or l.startswith('bootstrap'):
            cur = []; out.append((l.split(':')[0], cur)); continue
        f = l.split()
        if cur is not None and len(f) == 3 and f[0] in ('0', '1') and f[1] != 'time': cur.append((int(f[0]), float(f[1]), float(f[2])))
    return out
for s in ['South_der', 'South_anc', 'South_other']:
    for m in K:
        so, se = D / f'work/ahmm/{s}/{m}/stdout.txt', D / f'work/ahmm/{s}/{m}/stderr.txt'
        if not so.exists() or 'optimum' not in so.read_text(): continue
        txt = se.read_text(); main = txt.split('bootstrap no')[0]
        if m == 'pulse1':
            vals = [float(x) for l in main.splitlines() for x in l.split()[5:7] if re.match(r'^-?\d', l.strip()) and len(l.split()) >= 7]
        else:
            vals = [float(x) for x in re.findall(r'vertex:\s*\d+\s+lnl:\s*(-?[\d.e+]+)', main)]
        lnl = max(vals) if vals else np.nan
        B = blocks(so.read_text()); opt = [b for n, b in B if n == 'optimum'][0]; boots = [b for n, b in B if n == 'bootstrap']
        pulses = sorted([p for p in opt if p[0] == 1], key=lambda p: -p[1])
        r = dict(set=s, model=m, k=K[m], lnL=lnl, AIC=2 * K[m] - 2 * lnl, n_bootstraps=len(boots))
        for i, (_, t, pr) in enumerate(pulses, 1):
            bt = [sorted([p for p in b if p[0] == 1], key=lambda p: -p[1])[i - 1][1] for b in boots if len([p for p in b if p[0] == 1]) >= i]
            r.update({f'pulse{i}_time': t, f'pulse{i}_prop': pr, f'pulse{i}_time_lo': np.quantile(bt, .025) if bt else np.nan,
                      f'pulse{i}_time_hi': np.quantile(bt, .975) if bt else np.nan})
        rows.append(r)
T = pd.DataFrame(rows)
for s, x in T.groupby('set'):
    T.loc[x.index, 'dAIC'] = x.AIC - x.AIC.min()
    for a, b in [('pulse1', 'pulse2'), ('pulse2', 'pulse3')]:
        if {a, b} <= set(x.model):
            la, lb = x.set_index('model').lnL[a], x.set_index('model').lnL[b]; st = 2 * (lb - la)
            T.loc[x.index[x.model == b], f'LRT_vs_{a}'] = st; T.loc[x.index[x.model == b], f'p_vs_{a}'] = chi2.sf(max(st, 0), 2)
T.to_csv(D / 'results/s28_ahmm_model_comparison.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print(T.round(4).to_string(index=False))
