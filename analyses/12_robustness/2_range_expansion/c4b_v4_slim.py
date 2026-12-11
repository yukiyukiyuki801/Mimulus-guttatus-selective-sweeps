#!/usr/bin/env python3
"""C4b v4 (calibrated; started automatically after the A4 neutral calibration). Same 1-D stepping-stone
expansion and selection scenarios as v3 (Q = 20; B new mutation; C -style standing variant chosen at onset; retries from the saved
onset state), plus scenario N (neutral, same model). Demographic parameters are NOT drawn from the generic prior: each attempt resamples
one parameter set accepted by the A4 calibration for its region (design/c4b_v4_calibrated_draws.json; core size now/before and change
time, expansion timing, deme size, founders, bottleneck, migration, mutation, recombination, selfing). Selfing is native in SLiM
(setSelfingRate in every deme); the msprime initial core uses the coalescent selfing rescaling (sizes/(1+F), r(1-F)). s and KSRC are
drawn fresh as in v3. Args: scenario(B|C|N) region task NUSE MAXATT."""
import json, sys, subprocess, warnings, numpy as np, msprime, pyslim, tskit
warnings.simplefilter('ignore')
ROOT = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112'
SLIM = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/slim'
scen, region, task, nuse, maxatt = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
Q = 20; L = 550000
DRAWS = json.load(open(f'{ROOT}/design/c4b_v4_calibrated_draws.json'))[region]
TSPLIT = {'north': (404529, 518078), 'south': (562747, 651328), 'coast': (206729, 257081)}[region]  # coast: IM_N3 FSC split CI
OUT = f'{ROOT}/work/c4b/{scen}4'
K = 12 if region == 'north' else 3
far = {'north': [12, 12, 4], 'south': [8, 8, 6], 'coast': [6, 6, 5]}[region]; anc_n = {'north': 18, 'south': 23, 'coast': 23}[region]
log = open(f'{OUT}/{region}_t{task:03d}.log.tsv', 'a'); nok = 0
for att in range(maxatt):
    if nok >= nuse: break
    seed = 20261115 * 10 + {'B': 800000000, 'C': 900000000, 'N': 1000000000}[scen] + {'north': 0, 'south': 5000000, 'coast': 9000000}[region] + task * 1000 + att
    rng = np.random.default_rng(seed); s32 = int(seed % (2 ** 31 - 1)) + 1
    D = DRAWS[int(rng.integers(len(DRAWS)))]
    Nc, Nold, tch, T, frac, F, b, Nd, Nm, mu, r, sig = (D[k] for k in ['Nc', 'Nold', 'tchange', 'T', 'frac', 'F', 'b', 'Nd', 'Nm', 'mu', 'r', 'selfing'])
    m = Nm / Nd; Fi = sig / (2 - sig)
    s = float(np.exp(rng.uniform(np.log(1e-3), np.log(5e-2))))
    ksrc = int(rng.integers(K // 2 + 1, K + 1)) if K > 3 else int(rng.integers(1, K + 1))
    N0 = int(round((Nc if tch >= T else Nold) / Q))
    params = dict(region=region, model=f'{scen}4_slim_expansion_v4_calibrated', seed=int(seed), Q=Q, K=K, Nc=Nc, Nold=Nold, tchange=tch, selfing=sig, a4_seed=D['seed'], T=T, frac=frac, F=F, b=b,
                  Nd=Nd, Nm=Nm, m=m, mu=mu, r=r, s=s, ksrc=ksrc)
    # coalescent initial core
    dem0 = msprime.Demography(); dem0.add_population(name='p0', initial_size=N0 / (1 + Fi))
    if tch >= T: dem0.add_population_parameters_change(time=(tch - T) / Q, initial_size=Nold / Q / (1 + Fi), population='p0')
    ts0 = msprime.sim_ancestry(samples={'p0': N0}, demography=dem0, sequence_length=L, recombination_rate=r * Q * (1 - Fi), random_seed=s32, discrete_genome=True)
    if scen == 'C':
        rm = msprime.RateMap(position=[0, 250000, 300000, L], rate=[0, mu * Q, 0])
        ts0 = msprime.sim_mutations(ts0, rate=rm, model=msprime.SLiMMutationModel(type=1), random_seed=s32 + 1, discrete_genome=True)
    ts0 = pyslim.annotate(ts0, model_type='WF', tick=1, stage='late')
    if scen == 'C':   # pyslim.annotate resets mutation metadata: mark the core's candidate variants as SLiM type m1 (neutral)
        tb = ts0.dump_tables(); mds = [m_.metadata for m_ in ts0.mutations()]
        for md in mds:
            for ml in md['mutation_list']: ml['mutation_type'] = 1; ml['selection_coeff'] = 0.0
        tb.mutations.packset_metadata([tb.mutations.metadata_schema.validate_and_encode_row(md) for md in mds]); ts0 = tb.tree_sequence()
    init = f'{OUT}/tmp_{region}_t{task:03d}_a{att:03d}.init.trees'; ts0.dump(init)
    tf = init.replace('.init.trees', '.trees')
    sc = dict(K=K, ND=int(round(Nd / Q)), FOUND=int(max(2, round(F / Q))), BOT=int(max(1, round(b / Q))), MIG=min(m * Q, .25),
              TEXP=int(round(T / Q)), FRAC=frac, RREC=r * Q, SEL=s * Q, KSRC=ksrc, CMU=(mu * Q if scen == 'C' else 0.0), SELF=sig, TCH=(int(round((T - tch) / Q)) if tch < T else -1), NCNOW=int(round(Nc / Q)))
    cmd = [SLIM, '-l', '0', '-d', f'SCEN="{scen}"', '-d', f'INIT="{init}"', '-d', f'OUT="{tf}"', '-d', f'SEEDV={s32}']
    for k, v in sc.items(): cmd += ['-d', f'{k}={v}']
    res = subprocess.run(cmd + [f'{ROOT}/software/c4b_expansion_v4.slim'], capture_output=True, text=True)
    st = [l for l in res.stdout.splitlines() if l.startswith(('SAMPLED', 'LOST', 'NOTSWEPT', 'NOELIGIBLE'))]
    st = st[-1] if st else 'ERROR ' + res.stderr[-300:].replace('\n', ' ')
    params['slim_status'] = st
    log.write(f'{att}\t{st}\t{json.dumps(params)}\n'); log.flush()
    if st.startswith('SAMPLED'):
        ts = tskit.load(tf)
        alive = pyslim.individuals_alive_at(ts, 0)
        ipop = np.array([ts.individual(i).population for i in alive])
        keep = {0: list(rng.choice(alive[ipop == 0], anc_n, replace=False))}
        for j, n in enumerate(far): keep[K - j] = list(rng.choice(alive[ipop == K - j], n, replace=False))
        nodes = [nd for k in keep for i in keep[k] for nd in ts.individual(i).nodes]
        ts = ts.simplify(nodes, keep_input_roots=False, filter_individuals=True)
        selpos = int(st.split(' selpos ')[1].split()[0])   # selected site position reported by SLiM (-1 = neutral run)
        sel = [] if selpos < 0 else [(int(v.site.position), (v.genotypes > 0).astype(np.int8)) for v in ts.variants() if int(v.site.position) == selpos]
        ts2 = msprime.sim_mutations(ts, rate=mu * Q, model=msprime.BinaryMutationModel(), random_seed=s32 + 2, discrete_genome=True, keep=False)
        G = ts2.genotype_matrix().astype(np.int8); pos = ts2.tables.sites.position.astype(np.int64)
        if selpos >= 0 and len(sel) != 1: raise SystemExit(f'selected site not found uniquely at {selpos}: {len(sel)}')
        p0 = -1
        if sel:
            p0, g0 = sel[0]
            if p0 in set(pos.tolist()): G[pos == p0] = g0
            else:
                ix = np.searchsorted(pos, p0); pos = np.insert(pos, ix, p0); G = np.insert(G, ix, g0, axis=0)
        ind_index, c = {}, 0
        for k in keep: ind_index[k] = list(range(c, c + len(keep[k]))); c += len(keep[k])
        params.update(n_sites=int(len(pos)), sel_pos=p0, ind_index={str(k): [int(x) for x in v] for k, v in ind_index.items()})
        np.savez_compressed(f'{OUT}/{region}_t{task:03d}_a{att:03d}.npz', pos=pos, G=G, params=json.dumps(params))
        nok += 1
    subprocess.run(['rm', '-f', init, tf, tf + '.state.trees'])
    print(region, task, att, st, flush=True)
