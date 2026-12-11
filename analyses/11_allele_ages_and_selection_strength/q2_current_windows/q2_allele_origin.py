#!/usr/bin/env python3
"""Q2: do derived groups use more alleles that arose after the anc/der split, and ancestral groups more
pre-split standing alleles? Uses selection windows defined by P(hard)+P(soft) >= 0.7 (not hard/soft labels), and as a subset the
Garud native-400 H12 peaks (F1; hard-like = posterior > 0.5).
Per window and marker recipe (native top-1 iSAFE = PRIMARY: computed within the focal group on its own haplotypes, partner haplotypes
added only as iSAFE's recommended ~10% donors for near-fixed sweeps; maximum Hudson FST = sensitivity only, because choosing the most
anc/der-differentiated SNP pre-selects alleles absent or rare in the partner and so biases the partner-presence/origin measures) the existing Relate mutation age of the
Porch-polarised derived allele (three-pair table, FSC split references; no new Relate runs) is combined with:
  - age relative to the pair's FSC split (median age / split point) and the interval rule (pre: age lower95 > split upper95;
    post: age upper95 < split lower95; else ambiguous);
  - the derived allele's frequency in the partner group from ORIGINAL called genotypes (all-131 phase file used only for allele
    states, originally missing genotypes restored to missing, as in B1): absent (0), rare (< 0.10), common (>= 0.10).
Origin categories: private_young = age median < split AND partner absent/rare (consistent with post-split origin in the focal
lineage); shared_old = age median > split AND partner common (consistent with pre-split standing variation); other.
Unique mutations shared by several windows are counted once per group. anc-vs-der differences per pair: 1,000 bootstraps over
1-Mb genomic blocks. Writes results/Q2_marker_origin.tsv, results/Q2_origin_summary.tsv. Run with slim_origin_env + BCFtools."""
import json, subprocess, numpy as np, pandas as pd
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; W = f'{SS}/hardsoft_colonization_hypotheses_20261112'
PH = f'{SS}/h12_results_collected/h12_h2h1_100kb/snpable_masked/phased/by_chr/six_focal.{{c}}.variant_only.no_maf.snpable_masked.beagle_phased.vcf.gz'
UN = f'{SS}/ld_decay_six_focal_poplddecay_snpable_filtered/vcf/by_chr/six_focal.{{c}}.variant_only.no_maf.snpable_filtered.vcf.gz'
pm = dict(l.split()[:2] for l in open(f'{SS}/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv') if l.strip())
G = {('north', 'anc'): 'north_anc_node672', ('north', 'der'): 'north_der_node968', ('coast', 'anc'): 'coast_anc_node997',
     ('coast', 'der'): 'coast_der_node1057', ('south', 'anc'): 'south_anc_node1145_noSCH', ('south', 'der'): 'south_der_node1194'}
ACT = json.load(open(f'{SS}/diploshic_active_group_results_20261110.json'))['groups']
R = pd.read_csv(f'{SS}/relate_three_pair_FSC_comparison_20261111/results/dated_marker_classifications.tsv', sep='\t')
R = R[R.age_median.notna()].copy(); R['focal'] = [G[(p, t)] for p, t in zip(R.pair, R.target)]
R['partner'] = [G[(p, 'der' if t == 'anc' else 'anc')] for p, t in zip(R.pair, R.target)]
# target window of each record from the Relate task tables (markers can lie anywhere in the 550-kb context)
tw = []
for pair, f in [('north', f'{SS}/relate_north_current_windows_20261107/results/candidate_mutation_ages.tsv'),
                ('coast', f'{SS}/relate_coast_south_extension_20261110/coast/results/candidate_mutation_ages.tsv'),
                ('south', f'{SS}/relate_coast_south_extension_20261110/south/results/candidate_mutation_ages.tsv')]:
    t = pd.read_csv(f, sep='\t', usecols=['task_id', 'target', 'start0']).drop_duplicates(['task_id', 'target']); t['pair'] = pair; tw.append(t)
tw = pd.concat(tw).rename(columns={'start0': 't50'})
n0 = len(R); R = R.merge(tw, on=['pair', 'target', 'task_id'], how='left'); assert len(R) == n0
print('records without target window:', int(R.t50.isna().sum())); R = R.dropna(subset=['t50']); R['t50'] = R.t50.astype(int)
cs = pd.concat([pd.read_csv(v['root'] + '/results/empirical_predictions.tsv', sep='\t', usecols=['chrom', 'target_start0', 'central_sweep_score']).assign(focal=g) for g, v in ACT.items()])
R = R.merge(cs.rename(columns={'target_start0': 't50'}), on=['chrom', 't50', 'focal'], how='left')
F1 = pd.read_csv(f'{W}/results/F1_garud_peak_windows.tsv', sep='\t'); F1 = F1[F1.definition == 'native400SNP']
peak = {(g, c, s): p for g, c, s, p in zip(F1.group, F1.chrom, F1.start0, F1.post_hard)}
# frequencies from original calls
freq = {}
for ch, d in R.groupby('chrom'):
    pos = sorted(set(d.position1)); reg = ','.join(f'{ch}:{p}-{p}' for p in pos)
    run = lambda a: subprocess.run(['bash', '-lc', 'module load BCFtools/1.21-GCC-12.2.0; ' + a], capture_output=True, text=True, check=True).stdout
    S = run(f'bcftools query -l {PH.format(c=ch)}').split(); SU = run(f'bcftools query -l {UN.format(c=ch)}').split()
    miss = {}
    for l in run(f"bcftools query -r {reg} -f '%POS\\t%REF\\t%ALT[\\t%GT]\\n' {UN.format(c=ch)}").splitlines():
        f = l.split('\t')
        if len(f[1]) == 1 and len(f[2]) == 1: miss[int(f[0])] = {s for s, g in zip(SU, f[3:]) if '.' in g}
    for l in run(f"bcftools query -r {reg} -f '%POS\\t%REF\\t%ALT[\\t%TGT]\\n' {PH.format(c=ch)}").splitlines():
        f = l.split('\t')
        if len(f[1]) != 1 or len(f[2]) != 1: continue
        p = int(f[0])
        for grp in set(pm.values()):
            freq[(ch, p, grp)] = [b for s, gt in zip(S, f[3:]) if pm.get(s) == grp and s not in miss.get(p, set()) for b in gt.split('|')]
def fr(ch, p, grp, base):
    a = freq.get((ch, p, grp)); return np.nan if not a else sum(x == base for x in a) / len(a)
R['f_focal'] = [fr(c, p, g, b) for c, p, g, b in zip(R.chrom, R.position1, R.focal, R.derived)]
R['f_partner'] = [fr(c, p, g, b) for c, p, g, b in zip(R.chrom, R.position1, R.partner, R.derived)]
R['partner_state'] = pd.cut(R.f_partner, [-1e-9, 1e-9, .1, 1.0001], labels=['absent', 'rare', 'common']).astype(str)
R['age_over_split'] = R.age_median / R.split_point
R['origin'] = np.where((R.age_median < R.split_point) & R.partner_state.isin(['absent', 'rare']), 'private_young',
              np.where((R.age_median > R.split_point) & (R.partner_state == 'common'), 'shared_old', 'other'))
R['selection_window'] = R.central_sweep_score >= .7
R['garud_peak'] = [(g, c, t) in peak for g, c, t in zip(R.focal, R.chrom, R.t50)]
R['garud_hard_like'] = [peak.get((g, c, t), 0) > .5 for g, c, t in zip(R.focal, R.chrom, R.t50)]
R['block'] = R.chrom + ':' + (R.position1 // 1_000_000).astype(str)
R.to_csv(f'{W}/results/Q2_marker_origin.tsv', sep='\t', index=False)
rng = np.random.default_rng(20261115); rows = []
def summ(d):
    return dict(n=len(d), median_age_over_split=d.age_over_split.median(), frac_post=(d.interval_assignment == 'post').mean(), frac_pre=(d.interval_assignment == 'pre').mean(),
                frac_partner_absent_or_rare=d.partner_state.isin(['absent', 'rare']).mean(), frac_private_young=(d.origin == 'private_young').mean(), frac_shared_old=(d.origin == 'shared_old').mean())
for subset, mask in [('selection_windows', R.selection_window), ('garud_peaks', R.selection_window & R.garud_peak), ('garud_hard_like', R.selection_window & R.garud_hard_like)]:
    for (rec, pair), d in R[mask].groupby(['marker_recipe', 'pair']):
        d = d.drop_duplicates(['target', 'unique_mutation_id'])
        a, b = d[d.target == 'anc'], d[d.target == 'der']
        if len(a) < 5 or len(b) < 5: continue
        sa, sb = summ(a), summ(b); row = dict(subset=subset, recipe=rec, pair=pair, **{f'anc_{k}': v for k, v in sa.items()}, **{f'der_{k}': v for k, v in sb.items()})
        blocks = d.block.unique(); diffs = {k: [] for k in ['median_age_over_split', 'frac_post', 'frac_private_young', 'frac_shared_old', 'frac_partner_absent_or_rare']}
        for _ in range(1000):
            bs = pd.concat([d[d.block == x] for x in rng.choice(blocks, len(blocks), replace=True)])
            A, B = bs[bs.target == 'anc'], bs[bs.target == 'der']
            if len(A) < 3 or len(B) < 3: continue
            ssa, ssb = summ(A), summ(B)
            for k in diffs: diffs[k].append(ssb[k] - ssa[k])
        for k, v in diffs.items():
            row[f'der_minus_anc_{k}'] = sb[k] - sa[k]; row[f'der_minus_anc_{k}_CI'] = f'{np.nanquantile(v, .025):.3f} to {np.nanquantile(v, .975):.3f}'
        rows.append(row)
S = pd.DataFrame(rows); S['recipe_role'] = np.where(S.recipe == 'native_default_top1_iSAFE', 'primary', 'sensitivity_FST_biased_toward_private'); S = S.sort_values(['subset', 'recipe_role', 'pair']); S.to_csv(f'{W}/results/Q2_origin_summary.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
cols = ['subset', 'recipe', 'pair', 'anc_n', 'der_n', 'anc_median_age_over_split', 'der_median_age_over_split', 'der_minus_anc_median_age_over_split_CI',
        'anc_frac_private_young', 'der_frac_private_young', 'der_minus_anc_frac_private_young_CI', 'anc_frac_shared_old', 'der_frac_shared_old', 'der_minus_anc_frac_shared_old_CI']
print(S[cols].round(3).to_string(index=False))
# Alternative split references (added 15 Nov): FSC point, net-divergence T (T1, non-selection windows) and RCCR 0.5/0.75 crossings (T2).
# Point rules only (alternatives have no matching split interval): post = age_upper95 < split; pre = age_lower95 > split; else ambiguous.
T1 = pd.read_csv(f'{W}/results/T1_split_time_net_divergence.tsv', sep='\t'); T1 = T1[T1.subset == 'non_selection'].set_index('pair')
T2 = pd.read_csv(f'{W}/results/T2_split_time_RCCR.tsv', sep='\t').set_index('pair')
alt = []
for ref in ['FSC_point', 'net_divergence', 'RCCR50', 'RCCR75']:
    for (rec, pair), d in R[R.selection_window].groupby(['marker_recipe', 'pair']):
        sp = {'FSC_point': d.split_point.iloc[0], 'net_divergence': T1.loc[pair, 'T_gen'], 'RCCR50': T2.loc[pair, 't_rccr50'], 'RCCR75': T2.loc[pair, 't_rccr75']}[ref]
        d = d.drop_duplicates(['target', 'unique_mutation_id'])
        for tgt, x in d.groupby('target'):
            alt.append(dict(split_reference=ref, split_gen=sp, recipe=rec, pair=pair, target=tgt, n=len(x),
                            frac_median_after_split=(x.age_median < sp).mean(), frac_post_interval=(x.age_upper95 < sp).mean(),
                            frac_pre_interval=(x.age_lower95 > sp).mean(),
                            frac_post_and_partner_absent_or_rare=((x.age_median < sp) & x.partner_state.isin(['absent', 'rare'])).mean()))
A = pd.DataFrame(alt); A.to_csv(f'{W}/results/Q2_alternative_split_sensitivity.tsv', sep='\t', index=False)
print(A[A.recipe == 'native_default_top1_iSAFE'].round(3).to_string(index=False))
