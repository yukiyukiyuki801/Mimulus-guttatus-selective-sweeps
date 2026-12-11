"""geographic pooling test re-tabulated with the CURRENT rules (no new predictions).
Input: saved probabilities of geographic_pooling_reprediction_20261122 (own-group frozen CNN; true sampling-site subsets of >= 4 diploids
vs ten same-n random draws from the same focal group; runs/local_*/local_site_Chr_*.npz). Windows: original eligibility (common six-group
targets, >= 15% callable in every subwindow for the local subset and all ten controls) AND the current SNP filter (H6 keep_primary for the
focal group: >= 200 SNPs, >= 30% callable). Calls: P(H)+P(S) >= 0.9, typed by the 3-fold rule. Output per site: hard, soft, ambiguous
counts and hard share for the local subset and each control; mean control hard share and the control range."""
import glob, json, numpy as np, pandas as pd
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; G = f'{SS}/geographic_pooling_reprediction_20261122'; O = f'{SS}/robustness_current_rules_20261205'
CL = np.array(['hard', 'neutral', 'soft', 'linkedSoft', 'linkedHard'])
H = pd.read_csv(f'{SS}/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv', sep='\t')
keep = {(g, c, s) for g, c, s, k in zip(H.group, H.chrom, H.start0, H.keep_primary.astype(str)) if k == 'True'}
def call(p):
    sw = p[..., 0] + p[..., 2]; h, s = p[..., 0], p[..., 2]
    return np.where(sw < .9, 'none', np.where(h >= 3 * s, 'hard', np.where(s >= 3 * h, 'soft', 'ambiguous')))
rows = []
for d in sorted(glob.glob(f'{G}/runs/local_*')):
    case = json.load(open(f'{d}/completion.json'))['case']
    if case['classifier_role'] != 'own': continue
    paths = sorted(glob.glob(f'{d}/local_site_Chr_*.npz'))
    if not paths: continue
    P, E, C, K = [], [], [], []
    for p in paths:
        ch = 'Chr_' + p.rsplit('_', 1)[1].split('.')[0]
        with np.load(p) as z:
            names = list(z['names']); sizes = z['n']; P.append(z['probability']); E.append(z['min_callable']); C.append(z['common'])
            K.append(np.array([(case['group'], ch, int(s)) in keep for s in z['targets']]))
    P = np.concatenate(P, 1); E = np.concatenate(E, 1); C = np.concatenate(C); K = np.concatenate(K)
    for i, key in enumerate(names):
        if not key.startswith('site_'): continue
        tag = key[5:]; n = int(sizes[i]); ctl = [j for j, k in enumerate(names) if k.startswith(f'random{n}_{tag}_')]; assert len(ctl) == 10
        use = C & (E[[i] + ctl] >= .15).all(0) & K
        for r, j in enumerate([i] + ctl):
            c = call(P[j][use]); h, s, a = (c == 'hard').sum(), (c == 'soft').sum(), (c == 'ambiguous').sum()
            rows.append(dict(group=case['group'], site=tag, diploids=n, subset=names[j], kind='local' if r == 0 else 'random', windows=int(use.sum()),
                             hard=int(h), soft=int(s), ambiguous=int(a), hard_share=h / (h + s) if h + s else np.nan))
D = pd.DataFrame(rows); D.to_csv(f'{O}/results/pooling_current_rules_subsets.tsv', sep='\t', index=False)
S = D.groupby(['group', 'site', 'diploids', 'windows']).apply(lambda x: pd.Series(dict(
    local_hard=x[x.kind == 'local'].hard.iloc[0], local_soft=x[x.kind == 'local'].soft.iloc[0], local_hard_share=x[x.kind == 'local'].hard_share.iloc[0],
    random_hard_share_mean=x[x.kind == 'random'].hard_share.mean(), random_hard_share_min=x[x.kind == 'random'].hard_share.min(),
    random_hard_share_max=x[x.kind == 'random'].hard_share.max()))).reset_index()
S.to_csv(f'{O}/results/pooling_current_rules_summary.tsv', sep='\t', index=False); pd.set_option('display.width', 250); print(S.round(3).to_string(index=False))
