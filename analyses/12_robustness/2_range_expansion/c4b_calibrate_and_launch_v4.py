#!/usr/bin/env python3
"""C4b calibration (runs automatically after the A4 neutral array). Rejection ABC on six summary statistics, pooling round A4 and the widened round A5 (effective prior = their mixture)
(pi, Watterson theta, Tajima's D, folded singleton fraction, Fis, genotype r^2 at 1-5 kb), computed identically for empirical 550-kb
windows and simulated neutral windows. For each region the derived (der_pooled) and ancestral (anc_core) simulated samples are compared
jointly with their own empirical group: distance = Euclidean over both groups x six statistics, each standardised by the empirical
across-window MAD around the empirical median. The closest 10% of replicates per region are accepted. Outputs: accepted parameter sets
(design/c4b_v4_calibrated_draws.json), per-group fit and neutral call fractions among accepted vs all draws vs the empirical class
fractions (results/C4b_A4_calibration_*.tsv), then submits the v4 SLiM array (B/C/N, all three regions)."""
import glob, json, subprocess, numpy as np, pandas as pd
W = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112'
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'
ST = ['pi', 'thetaW', 'tajD', 'singleton_frac', 'Fis', 'r2_1_5kb']
E = pd.concat([pd.read_csv(f, sep='\t').rename(columns={'F': 'Fis'}) for f in glob.glob(f'{W}/results/C4b_adequacy_empirical_windows*.tsv')])
E = E.drop_duplicates(['group', 'chrom', 'start'])
S = pd.concat([pd.read_csv(f, sep='\t') for f in glob.glob(f'{W}/work/c4b/stats_A4_*.tsv') + glob.glob(f'{W}/work/c4b/stats_A5_*.tsv')])
S['file'] = S.source + '/' + S.file   # A4 and A5 reuse file names
C = pd.concat([pd.read_csv(f, sep='\t').assign(file=lambda d, f=f: f.split('calls_')[1].split('_')[0] + '/' + d.file) for f in glob.glob(f'{W}/work/c4b/calls_A4_*.tsv') + glob.glob(f'{W}/work/c4b/calls_A5_*.tsv')])
C = C[C['sample'].isin(['der_pooled', 'anc_core'])][['file', 'sample', 'call']].rename(columns={'sample': 'set'})
S = S.merge(C, on=['file', 'set'], how='left')
ACT = json.load(open(f'{SS}/diploshic_active_group_results_20261110.json'))['groups']
emp_cls = {g: pd.read_csv(v['root'] + '/results/empirical_predictions.tsv', sep='\t').predicted_class.value_counts(normalize=True) for g, v in ACT.items()}
REG = {'north': ('north_der_node968', 'north_anc_node672'), 'south': ('south_der_node1194', 'south_anc_node1145_noSCH'),
       'coast': ('coast_der_node1057', 'coast_anc_node997')}
draws, acc_all, summ = {}, [], []
for reg, (gd, ga) in REG.items():
    sd = S[(S.region == reg) & (S.set == 'der_pooled')].set_index('file'); sa = S[(S.region == reg) & (S.set == 'anc_core')].set_index('file')
    files = sd.index.intersection(sa.index); dist = np.zeros(len(files))
    for g, s_ in [(gd, sd), (ga, sa)]:
        e = E[E.group == g]
        for st in ST:
            med = e[st].median(); mad = (e[st] - med).abs().median() * 1.4826
            dist += ((s_.loc[files, st].values - med) / mad) ** 2
    dist = np.sqrt(dist); cut = np.quantile(dist, 0.10); acc = files[dist <= cut]
    pcols = [c for c in sd.columns if c.startswith('par_')]
    P = sd.loc[acc, pcols].rename(columns=lambda c: c[4:])
    draws[reg] = P.reset_index(drop=True).to_dict('records')
    for g, s_, setn in [(gd, sd, 'der_pooled'), (ga, sa, 'anc_core')]:
        e = E[E.group == g]
        row = dict(region=reg, group=g, set=setn, n_sim=len(files), n_accepted=len(acc))
        for st in ST:
            row[f'emp_{st}'] = e[st].median(); row[f'acc_{st}'] = s_.loc[acc, st].median(); row[f'all_{st}'] = s_.loc[files, st].median()
        for k in ['soft', 'hard', 'linkedSoft', 'linkedHard', 'neutral']:
            row[f'acc_call_{k}'] = float((s_.loc[acc, 'call'] == k).mean()); row[f'all_call_{k}'] = float((s_.loc[files, 'call'] == k).mean())
            row[f'emp_class_{k}'] = float(emp_cls[g].get(k, 0))
        summ.append(row)
    x = sd.loc[acc].reset_index(); x['region'] = reg; x['distance'] = dist[dist <= cut]; acc_all.append(x)
    print(reg, 'accepted', len(acc), 'of', len(files))
pd.DataFrame(summ).to_csv(f'{W}/results/C4b_A4_calibration_summary.tsv', sep='\t', index=False)
pd.concat(acc_all).to_csv(f'{W}/results/C4b_A4_calibration_accepted.tsv', sep='\t', index=False)
post = pd.concat(acc_all); pc = [c for c in post.columns if c.startswith('par_')]
post.groupby('region')[pc].quantile([.05, .5, .95]).to_csv(f'{W}/results/C4b_A4_calibration_posterior_quantiles.tsv', sep='\t')
json.dump(draws, open(f'{W}/design/c4b_v4_calibrated_draws.json', 'w'))
out = subprocess.run(['sbatch', f'{W}/software/c4b_v4_array.sbatch'], capture_output=True, text=True)
print(out.stdout, out.stderr)
json.dump(dict(status='calibrated_v4_submitted', submit=out.stdout.strip(), stats=ST, accept='closest 10% per region, joint der+anc'),
          open(f'{W}/results/C4b_A4_calibration_completion.json', 'w'), indent=1)
