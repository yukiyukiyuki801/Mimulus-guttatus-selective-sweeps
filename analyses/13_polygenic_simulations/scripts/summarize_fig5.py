"""per-replicate and per-cell summary of all Tier 1 polygenic SLiM runs for Fig 5E-G / S18 Fig.
Framing (user, 9 Dec 2026): sensitivity of sweep type to optimum shift, effect size and bottleneck under the fitted FSC demography; no fitting.
Sweep / soft definitions as run_branch.py truth(): positive-effect trait allele (either sign in S = 0 controls is NOT used here: controls
are counted with positive-effect alleles only, matching shifted runs), sample freq >= 0.5 and >= 0.25 above onset freq; soft = >= 2 onset
lineages each >= 5% of carriers. Origin: pre-split standing / post-split standing / new after the shift.
Inputs (step change only; '_grad' and smoke runs excluded): results/ (main grid, 8k), results_broad8k/, results_broad20k/,
results_noshift/ (S = 0, 8k), results_noshift_Ton20000/ (S = 0, 20k).
Outputs: results_summary/fig5_per_rep.tsv.gz (one row per replicate x population x treatment) and fig5_cells.tsv (per cell: reps,
sweeps/rep, soft share, origin fractions, matched no-shift baseline sweeps/rep and soft share, excess sweeps/rep and excess soft share
with 2000-replicate bootstrap 95% intervals, seed 20261210)."""
import glob, json, os, numpy as np, pandas as pd
D = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/polygenic_twopop_fsc_20261129'; O = f'{D}/results_summary'
ROOTS = {'results': 'main', 'results_broad8k': 'broad', 'results_broad20k': 'broad', 'results_noshift': 'noshift', 'results_noshift_Ton20000': 'noshift'}
rows = []
for root, grid in ROOTS.items():
    for j in glob.glob(f'{D}/{root}/*/rep_*.json'):
        t = os.path.basename(os.path.dirname(j))
        if t.endswith('_grad') or t.startswith('smoke'): continue
        d = json.load(open(j)); tsv = j[:-5] + '.tsv'
        if d.get('status') != 'ok' or not os.path.exists(tsv): continue
        if root == 'results' and d['S'] == 0: continue          # older S0 controls in results/ are superseded by results_noshift/
        ts = d['stage1']['burn'] + 1
        x = pd.read_csv(tsv, sep='\t'); x = x[x.effect > 0]
        x['origin'] = np.where(~x.standing, 'new', np.where(x.origin_tick <= ts, 'pre_split', 'post_split_standing'))
        for pop in ['anc', 'der']:
            y = x[x['pop'] == pop]
            r = dict(grid=grid, treatment=t, clade=d['clade'], sigma=d['sigma'], S=d['S'], pairing=d['pairing'], S_anc=d['S_anc'], S_der=d['S_der'],
                     founder=d['founder'], T_on=d['T_on'], rep=d['rep'], pop=pop, n=len(y), soft=int((y.true_type == 'soft').sum()))
            for o in ['pre_split', 'post_split_standing', 'new']: r[f'n_{o}'] = int((y.origin == o).sum())
            rows.append(r)
R = pd.DataFrame(rows); R.to_csv(f'{O}/fig5_per_rep.tsv.gz', sep='\t', index=False)
key = ['clade', 'sigma', 'founder', 'T_on', 'pop']
base = {k: g for k, g in R[R.grid == 'noshift'].groupby(key)}
rng = np.random.default_rng(20261210); B = 2000
def boot(g): i = rng.integers(0, len(g), (B, len(g))); return g.n.values[i].mean(1), g.soft.values[i].mean(1)
out = []
for k, g in R.groupby(['grid', 'S', 'pairing', 'S_anc', 'S_der'] + key):
    r = dict(zip(['grid', 'S', 'pairing', 'S_anc', 'S_der'] + key, k)); n = g.n.sum()
    r.update(reps=g.rep.nunique(), sweeps_per_rep=g.n.mean(), soft_share=g.soft.sum() / n if n else np.nan,
             **{f'frac_{o}': g[f'n_{o}'].sum() / n if n else np.nan for o in ['pre_split', 'post_split_standing', 'new']})
    b = base.get(tuple(r[c] for c in key))
    if r['grid'] != 'noshift' and b is not None:
        bn_ = b.n.sum(); r.update(base_reps=b.rep.nunique(), base_sweeps_per_rep=b.n.mean(), base_soft_share=b.soft.sum() / bn_ if bn_ else np.nan)
        on, os_ = boot(g); bn, bs = boot(b); ex = on - bn
        r.update(excess_sweeps=g.n.mean() - b.n.mean(), excess_lo=np.percentile(ex, 2.5), excess_hi=np.percentile(ex, 97.5))
        if r['excess_lo'] > 0 and r['excess_sweeps'] >= 1:
            with np.errstate(divide='ignore', invalid='ignore'): sh = np.clip((os_ - bs) / ex, 0, 1)
            r.update(excess_soft_share=min(1, max(0, (g.soft.mean() - b.soft.mean()) / r['excess_sweeps'])),
                     excess_soft_lo=np.nanpercentile(sh, 2.5), excess_soft_hi=np.nanpercentile(sh, 97.5))
    out.append(r)
C = pd.DataFrame(out); C['R'] = np.where(C.S_der > 0, C.S_anc / C.S_der.replace(0, np.nan), np.nan)
C.round(4).to_csv(f'{O}/fig5_cells.tsv', sep='\t', index=False)
print(len(R), 'rep rows;', len(C), 'cells'); print(C.groupby(['grid', 'clade', 'T_on']).reps.agg(['size', 'min', 'max']))
