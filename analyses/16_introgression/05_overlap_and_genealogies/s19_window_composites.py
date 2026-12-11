#!/usr/bin/env python3
"""data for two composite figures of candidate windows introgressed from non-guttatus species.
Windows (from results/selected_candidate_windows.tsv; all RNDmin-supported). W2 turned out to reflect glaucescens-specific divergence (core allele ~fixed in all guttatus and most species, 6% in glaucescens), so W3 was added:
  W1 nasutus -> South (P1 gutC), Chr_08:23,050,000-23,100,000;  W2 southern_decorus -> North (P1 glaucescens), Chr_08:3,650,000-3,700,000;  W3 nasutus -> South, Chr_14:21,750,000-21,800,000.
Donor-diagnostic SNPs inside the 50-kb window: Porch-polarised derived allele at frequency >= 0.8 in the donor and <= 0.1 in P1
(species-level merged VCF, original calls). Core SNP = diagnostic SNP with the highest recipient frequency that is also in the
recipient pair's phase (Relate extension inputs, original-call parity), as in s15. Outputs per window (work/composites/):
  map.tsv     core derived-allele frequency per guttatus merged population (new_pop; original calls, DP/QUAL-filtered merged VCF)
              plus per-site frequencies for the donor and P1 species (N1 coordinates);
  groups.tsv  core-allele and mean diagnostic-allele frequency in the six guttatus groups and all species sets;
  tracks.tsv  +-275 kb: fdM / D / dxy (fixed 50-kb Dsuite windows for this trio), pi / Tajima's D for recipient anc and der and their
              FST (25-kb, 30% callable), diPloSHIC calls of recipient anc and der;
  ehh.tsv     EHH (Sabeti 2002) around the core for donor-like and other haplotypes in recipient anc and der, up to 250 kb.
Run with slim_origin_env (numpy/pandas) and BCFtools module."""
import json, subprocess, numpy as np, pandas as pd, os
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113'
SS = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; B = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4'
W = [dict(tag='W1_nasutus_South', donor='nasutus', P1='gutC', P2='gutS', pair='south', chrom='Chr_08', s0=23050000,
          phase=f'{SS}/relate_coast_south_extension_20261110/south/inputs', na=23, anc='south_anc_node1145_noSCH', der='south_der_node1194'),
     dict(tag='W2_sdecorus_North', donor='southern_decorus', P1='glaucescens', P2='gutN', pair='north', chrom='Chr_08', s0=3650000,
          phase=f'{SS}/relate_north_current_windows_20261107/inputs', na=18, anc='north_anc_node672', der='north_der_node968'),
     dict(tag='W3_nasutus_South', donor='nasutus', P1='gutC', P2='gutS', pair='south', chrom='Chr_14', s0=21750000,
          phase=f'{SS}/relate_coast_south_extension_20261110/south/inputs', na=23, anc='south_anc_node1145_noSCH', der='south_der_node1194')]
# central sweep windows (user request 15 Nov: introgression candidates that are central hard/soft sweep calls in the recipient)
for _tag, _c, _s0 in [('W4_nasutus_South_derHard', 'Chr_08', 300000), ('W5_nasutus_South_soft', 'Chr_12', 600000), ('W6_nasutus_South_derHard', 'Chr_14', 8450000), ('W7_nasutus_South_der', 'Chr_09', 21050000), ('W8_nasutus_South_PHYA', 'Chr_14', 6350000), ('W9_nasutus_South_IBR5_HAC1', 'Chr_08', 17300000), ('W10_nasutus_South_4CL2', 'Chr_09', 21900000)]:  # W9/W10 added 5 Dec 2026 for the paper figure
    W.append(dict(tag=_tag, donor='nasutus', P1='gutC', P2='gutS', pair='south', chrom=_c, s0=_s0,
                  phase=f'{SS}/relate_coast_south_extension_20261110/south/inputs', na=23, anc='south_anc_node1145_noSCH', der='south_der_node1194'))
import sys as _s
if len(_s.argv) > 1: W = [w for w in W if w['tag'] in _s.argv[1].split(',')]
FL = 275000
bash = lambda c: subprocess.run(['bash', '-lc', c], capture_output=True, text=True).stdout
sets = pd.read_csv(f'{R}/dsuite/sets/main_SETS.txt', sep='\t', header=None, names=['s', 't']); tax = dict(zip(sets.s, sets.t))
DOS = {'0/0': 0., '0|0': 0., '0/1': 1., '1/0': 1., '0|1': 1., '1|0': 1., '1/1': 2., '1|1': 2.}
meta = pd.read_csv(f'{SS}/population_sweeps_existing_classifiers_20261114/design/sample_metadata_662.tsv', sep='\t').set_index('BAM')
pm = pd.read_csv(f'{SS}/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv', sep='\t', header=None, names=['s', 'g']).set_index('s').g
ng = pd.read_csv(f'{SS}/nonguttatus_overlap_introgression_20261112/results/N1_nonguttatus_samples.tsv', sep='\t').set_index('sample')
ACT = json.load(open(f'{SS}/diploshic_active_group_results_20261110.json'))['groups']
gs = pd.read_csv(f'{SS}/window_stats_25kb_callable30_20261108/results/group_stats_25kb.tsv.gz', sep='\t', usecols=['chrom', 'start0', 'end0', 'group', 'pi', 'tajimas_d', 'mask_pass30'] if False else None, nrows=0).columns
G25 = pd.read_csv(f'{SS}/window_stats_25kb_callable30_20261108/results/group_stats_25kb.tsv.gz', sep='\t')
P25 = pd.read_csv(f'{SS}/window_stats_25kb_callable30_20261108/results/pair_stats_25kb.tsv.gz', sep='\t')
FD = pd.read_csv(f'{R}/results/selected_window_fdM_fixed50kb.tsv.gz', sep='\t')
# statistics used in the candidate-gene figures (climate_candidate_gene_figures_20261111/software/prepare.py)
S25 = f'{SS}/window_stats_25kb_callable30_20261108/results'
INT = pd.read_csv(f'{S25}/current_sweep_diversity_GEA_integrated_25kb.tsv.gz', sep='\t', usecols=['chrom', 'start0', 'end0', 'group', 'pass_primary', 'H12_25kb', 'H12_25kb_pass_primary', 'native_w400_median_H12', 'fst', 'dxy'])
PBS = pd.read_csv(f'{S25}/pbs_stats_25kb.tsv.gz', sep='\t', usecols=['chrom', 'start0', 'end0', 'pbs_id', 'focal', 'pass_primary', 'pbs_focal'])
WZA = pd.read_csv(f'{S25}/GEA_author_WZA_25kb.tsv.gz', sep='\t', usecols=['chrom', 'start0', 'end0', 'PC', 'Z', 'master_pass30', 'empirical_top1pct'])
CLR = pd.read_csv(f'{SS}/sweepfinder2_six_groups_20261026/results/calibrated_position_scores.tsv', sep='\t', usecols=['group_id', 'chrom', 'position1', 'CLR'])
CLRT = pd.read_csv(f'{SS}/sweepfinder2_six_groups_20261026/results/neutral_thresholds_and_heldout_FPR.tsv', sep='\t')
os.makedirs(f'{R}/work/composites', exist_ok=True)
for w in W:
    out = f'{R}/work/composites/{w["tag"]}'; c, s0 = w['chrom'], w['s0']
    snames = bash(f"module load BCFtools/1.21-GCC-12.2.0; bcftools query -l {R}/dsuite/vcf/{c}.vcf.gz").split()
    it = np.array([tax.get(n, 'NA') for n in snames])
    q = bash(f"module load BCFtools/1.21-GCC-12.2.0; bcftools query -r {c}:{s0 + 1}-{s0 + 50000} -f '%POS\\t%REF\\t%ALT[\\t%GT]\\n' {R}/dsuite/vcf/{c}.vcf.gz")
    recs = []
    for l in q.splitlines():
        f = l.split('\t')
        if len(f[1]) != 1 or len(f[2]) != 1: continue
        g = np.array([DOS.get(x, np.nan) for x in f[3:]]); po = np.nanmean(g[it == 'Outgroup'])
        if not np.isfinite(po) or po == 1: continue
        if po == 2: g = 2 - g
        fr = lambda t: np.nanmean(g[it == t]) / 2
        if fr(w['donor']) >= .8 and fr(w['P1']) <= .1: recs.append((int(f[0]), f[2] if po == 0 else f[1], g))
    if not recs: print(w['tag'], 'no diagnostic SNPs'); continue
    # phase
    pos_all, H, der_all = [], [], []
    for blk in range((s0 - 250000) // 1000000, (s0 + 300000) // 1000000 + 1):
        fp = f'{w["phase"]}/{c}/block_{blk:03d}.npz'
        if os.path.exists(fp):
            z = np.load(fp); pos_all.append(z['positions']); H.append(z['haplotypes']); der_all.append(np.where(z['flip'], z['REF'], z['ALT']))
    pos_all = np.concatenate(pos_all) + 1; H = np.concatenate(H); der_all = np.concatenate(der_all)
    o = np.argsort(pos_all); pos_all, H, der_all = pos_all[o], H[o], der_all[o]
    na = w['na']; idx = {p: i for i, p in enumerate(pos_all)}
    cand = [(p, d, g) for p, d, g in recs if p in idx and der_all[idx[p]] == d and H[idx[p], 2 * na:].sum() >= 2]
    gfreq = lambda g, sel: np.nanmean(g[sel]) / 2
    rec_sel = it == w['P2']
    core = max(cand, key=lambda x: (gfreq(x[2], rec_sel), -x[0])) if cand else max(recs, key=lambda x: (gfreq(x[2], rec_sel), -x[0]))
    cp, cd, cg = core; diag = np.array([g for _, _, g in recs])
    # map: guttatus merged populations + donor / P1 sites
    rows = []
    gsel = np.array([n in meta.index for n in snames])
    df = pd.DataFrame(dict(sample=np.array(snames)[gsel], dos=cg[gsel])); df['pop'] = df['sample'].map(meta.new_pop)
    df['Lat'] = df['sample'].map(meta.Lat); df['Long'] = df['sample'].map(meta.Long)
    for p_, d in df.dropna(subset=['dos']).groupby('pop'):
        rows.append(dict(kind='guttatus', site=str(p_), Lat=d.Lat.mean(), Long=d.Long.mean(), n_called_chrom=2 * len(d), freq=d.dos.mean() / 2,
                         group=','.join(sorted(set(pm.get(s, 'other') for s in d['sample'])))))
    for t in [w['donor'], w['P1']]:
        sel = it == t; d = pd.DataFrame(dict(sample=np.array(snames)[sel], dos=cg[sel])); d = d[d['sample'].isin(ng.index)]
        d['site'] = d['sample'].map(ng.site_name); d['Lat'] = d['sample'].map(ng.Lat); d['Long'] = d['sample'].map(ng.Long)
        for s_, e in d.dropna(subset=['dos', 'Lat']).groupby('site'):
            rows.append(dict(kind=t, site=s_, Lat=e.Lat.mean(), Long=e.Long.mean(), n_called_chrom=2 * len(e), freq=e.dos.mean() / 2, group=t))
    pd.DataFrame(rows).to_csv(f'{out}.map.tsv', sep='\t', index=False)
    # group frequencies
    gr = []
    lab = np.array([pm.get(n, tax.get(n, 'NA')) if n in pm.index else tax.get(n, 'NA') for n in snames])
    for L_ in sorted(set(lab)):
        sel = lab == L_
        if sel.sum() == 0 or L_ in ('NA',): continue
        gr.append(dict(set=L_, n=int(sel.sum()), core_freq=gfreq(cg, sel), mean_diag_freq=float(np.nanmean(np.nanmean(diag[:, sel], 1)) / 2)))
    pd.DataFrame(gr).to_csv(f'{out}.groups.tsv', sep='\t', index=False)
    # tracks
    a, b = s0 - 250000, s0 + 300000
    fd = FD[(FD.chrom == c) & (FD.P2 == w['P2']) & (FD.P3 == w['donor']) & (FD.start0 >= a) & (FD.start0 < b)][['start0', 'end0', 'f_dM', 'D', 'dxy_P2P3', 'dxy_P1P3']]
    tr = [dict(track=k, start0=r.start0, end0=r.end0, value=getattr(r, k), group='trio') for r in fd.itertuples() for k in ['f_dM', 'D', 'dxy_P2P3', 'dxy_P1P3']]
    g25 = G25[(G25.chrom == c) & (G25.start0 >= a) & (G25.start0 < b) & G25.group.isin([w['anc'], w['der']])]
    tdc = [x for x in G25.columns if 'tajima' in x.lower()][0]
    for r in g25.itertuples():
        tr += [dict(track='pi', start0=r.start0, end0=r.end0, value=r.pi, group=r.group), dict(track='TajimaD', start0=r.start0, end0=r.end0, value=getattr(r, tdc), group=r.group)]
    fcol = [x for x in P25.columns if x.lower().startswith('fst')][0]; p1c, p2c = [x for x in P25.columns if x.lower() in ('pop1', 'group1', 'pop_1')], [x for x in P25.columns if x.lower() in ('pop2', 'group2', 'pop_2')]
    if p1c and p2c:
        p25 = P25[(P25.chrom == c) & (P25.start0 >= a) & (P25.start0 < b) & (((P25[p1c[0]] == w['anc']) & (P25[p2c[0]] == w['der'])) | ((P25[p1c[0]] == w['der']) & (P25[p2c[0]] == w['anc'])))]
        tr += [dict(track='FST_anc_der', start0=r['start0'], end0=r['end0'], value=r[fcol], group='pair') for _, r in p25.iterrows()]
    it_ = INT[(INT.chrom == c) & (INT.start0 >= a) & (INT.start0 < b) & INT.group.isin([w['anc'], w['der']])]
    for r in it_.itertuples():
        if str(r.pass_primary) == 'True':
            tr.append(dict(track='H12_400SNP', start0=r.start0, end0=r.end0, value=r.native_w400_median_H12, group=r.group))
            if str(r.H12_25kb_pass_primary) == 'True': tr.append(dict(track='H12_25kb', start0=r.start0, end0=r.end0, value=r.H12_25kb, group=r.group))
    pb = PBS[(PBS.chrom == c) & (PBS.start0 >= a) & (PBS.start0 < b) & PBS.focal.isin([w['anc'], w['der']]) & (PBS.pass_primary.astype(str) == 'True')]
    tr += [dict(track='PBS', start0=r.start0, end0=r.end0, value=r.pbs_focal, group=r.pbs_id) for r in pb.itertuples()]
    wz = WZA[(WZA.chrom == c) & (WZA.start0 >= a) & (WZA.start0 < b) & (WZA.master_pass30.astype(str) == 'True')]
    tr += [dict(track='WZA', start0=r.start0, end0=r.end0, value=r.Z, group=r.PC, call=str(r.empirical_top1pct)) for r in wz.itertuples()]
    cl = CLR[(CLR.chrom == c) & (CLR.position1 > a) & (CLR.position1 <= b) & CLR.group_id.isin([w['anc'], w['der']])]
    tr += [dict(track='CLR', start0=r.position1 - 1000, end0=r.position1 + 1000, value=r.CLR, group=r.group_id) for r in cl.itertuples()]
    for g_ in [w['anc'], w['der']]:
        t_ = CLRT[(CLRT.pair == w['pair']) & (CLRT.target == ('anc' if g_ == w['anc'] else 'der')) & (CLRT.nominal_FPR == 0.01)]
        if len(t_): tr.append(dict(track='CLR_threshold_FPR01', start0=a, end0=b, value=float(t_.CLR_threshold.iloc[0]), group=g_))
    for g_ in [w['anc'], w['der']]:
        e = pd.read_csv(ACT[g_]['root'] + '/results/empirical_predictions.tsv', sep='\t')
        e = e[(e.chrom == c) & (e.target_start0 >= a) & (e.target_start0 < b)]
        tr += [dict(track='diploshic', start0=r.target_start0, end0=r.target_end0, value=r.central_sweep_score, group=g_, call=r.predicted_class) for r in e.itertuples()]  # value = P(hard)+P(soft)
    pd.DataFrame(tr).to_csv(f'{out}.tracks.tsv', sep='\t', index=False)
    # EHH
    ehh = []
    if cp in idx:
        ci = idx[cp]
        for grp, hidx in (('anc', np.arange(2 * na)), ('der', np.arange(2 * na, H.shape[1]))):
            for st in (1, 0):
                hs = hidx[H[ci, hidx] == st]; n = len(hs)
                if n < 2: continue
                for dirn, rr in (('left', range(ci, -1, -1)), ('right', range(ci, len(pos_all)))):
                    for j in rr:
                        lo, hi = (j, ci) if dirn == 'left' else (ci, j)
                        _, cnt = np.unique(H[lo:hi + 1][:, hs].T, axis=0, return_counts=True)
                        e = float((cnt * (cnt - 1)).sum() / (n * (n - 1))); d = int(pos_all[j]) - int(cp)
                        ehh.append(dict(group=grp, state='donor-like' if st == 1 else 'other', n_haps=n, dist_bp=d, EHH=e))
                        if e < .01 or abs(d) > 250000: break
    pd.DataFrame(ehh).to_csv(f'{out}.ehh.tsv', sep='\t', index=False)
    json.dump(dict(window=w['tag'], chrom=c, start0=s0, donor=w['donor'], P1=w['P1'], recipient=w['P2'], n_diagnostic=len(recs),
                   core_pos1=int(cp), core_in_phase=bool(cp in idx), core_recipient_freq=float(gfreq(cg, rec_sel))), open(f'{out}.core.json', 'w'), indent=1)
    print(w['tag'], 'diagnostic', len(recs), 'core', cp, 'in phase', cp in idx)
