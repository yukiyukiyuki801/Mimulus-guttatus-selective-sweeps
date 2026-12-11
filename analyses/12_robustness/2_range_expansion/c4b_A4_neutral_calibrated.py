#!/usr/bin/env python3
"""C4b-A4/A5 (A5 = second, widened calibration round; pass "A5" as 4th arg): NEUTRAL spatial expansion with a broadened prior for calibration against the empirical data of all
six groups (msprime, slim_origin_env). 1-D stepping stone: core deme 0 plus K demes colonised sequentially (North K=12 ~3,200 km;
South K=3 ~400 km; Coast K=3 ~640 km). Per replicate:
  expansion start T ~ U(0.7 x lower, 1.3 x upper) of the pair's FSC split 95% interval (North IM_N3 404,529-518,078; South SC_N3
  562,747-651,328; Coast IM_N3 206,729-257,081); deme founding spacing T*frac/(K-1), frac U(0.3, 0.95);
  core size now logU(3e4, 1e6) diploid, core size before a step change logU(3e4, 1e6), change time logU(1e3, 1e6) generations ago
  (growth or decline, to allow the negative Tajima's D of the ancestral groups);
  founders logU(5, 1000) for U(5, 50) generations; deme size logU(1e3, 1e5); neighbour Nm logU(0.1, 50);
  mutation U(7e-9, 2.3e-8); recombination exponential mean 4e-8 <= 8e-8 (classifier priors);
  selfing rate sigma U(0, 0.7), shared by all demes: F = sigma/(2-sigma); approximated by the standard coalescent rescaling
  (population sizes / (1+F), recombination x (1-F); Nordborg 2000) plus individual-level inbreeding: each sampled diploid has both
  haplotypes identical by descent with probability F (excess homozygosity).
Saves the same npz format as C4b-A. Args: region task nrep."""
import json, sys, numpy as np, msprime
region, task, nrep = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
RND = sys.argv[4] if len(sys.argv) > 4 else 'A4'
# A5 widened ranges (after round 1 under-fitted diversity, ancestral Tajima's D, Coast Fis and North-der LD):
# core now logU(3e4, 3e6); core before logU(3e3, 3e6); deme logU(1e3, 3e5); Nm logU(0.05, 50); selfing U(0, 0.95)
PR = dict(A4=dict(nc=(3e4, 1e6), nold=(3e4, 1e6), nd=(1e3, 1e5), nm=(.1, 50), sig=.7),
          A5=dict(nc=(3e4, 3e6), nold=(3e3, 3e6), nd=(1e3, 3e5), nm=(.05, 50), sig=.95))[RND]
OUT = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/work/c4b/' + RND
K = {'north': 12, 'south': 3, 'coast': 3}[region]
far = {'north': [12, 12, 4], 'south': [8, 8, 6], 'coast': [6, 6, 5]}[region]; anc_n = {'north': 18, 'south': 23, 'coast': 23}[region]
TS = {'north': (404529, 518078), 'south': (562747, 651328), 'coast': (206729, 257081)}[region]
lu = lambda rng, a, b: float(np.exp(rng.uniform(np.log(a), np.log(b))))
for rep in range(nrep):
    seed = 20261116 * 10 + (0 if RND == 'A4' else 300000000) + {'north': 0, 'south': 5000000, 'coast': 9000000}[region] + task * 1000 + rep
    rng = np.random.default_rng(seed)
    T = rng.uniform(.7 * TS[0], 1.3 * TS[1]); frac = rng.uniform(.3, .95)
    Nc = lu(rng, *PR['nc']); Nold = lu(rng, *PR['nold']); tch = lu(rng, 1e3, 1e6)
    F = lu(rng, 5, 1000); b = rng.uniform(5, 50); Nd = lu(rng, *PR['nd']); Nm = lu(rng, *PR['nm']); m = Nm / Nd
    mu = rng.uniform(7e-9, 2.3e-8)
    while True:
        r = rng.exponential(4e-8)
        if r <= 8e-8: break
    sig = rng.uniform(0, PR['sig']); Fi = sig / (2 - sig); sc = 1 / (1 + Fi)
    tcol = [None] + [T - (i - 1) * T * frac / (K - 1) for i in range(1, K + 1)]
    dem = msprime.Demography()
    dem.add_population(name='d0', initial_size=Nc * sc, initially_active=True)
    for i in range(1, K + 1): dem.add_population(name=f'd{i}', initial_size=Nd * sc, initially_active=True)
    for i in range(K): dem.set_symmetric_migration_rate([f'd{i}', f'd{i + 1}'], m)
    for i in range(1, K + 1):
        dem.add_population_parameters_change(time=max(tcol[i] - b, 1e-3), initial_size=F * sc, population=f'd{i}')
        dem.add_symmetric_migration_rate_change(time=tcol[i] - 0.5, populations=[f'd{i - 1}', f'd{i}'], rate=0)
        dem.add_population_split(time=tcol[i], derived=[f'd{i}'], ancestral=f'd{i - 1}')
    dem.add_population_parameters_change(time=tch, initial_size=Nold * sc, population='d0')
    dem.sort_events()
    samples = [msprime.SampleSet(anc_n, population='d0', ploidy=2)] + [msprime.SampleSet(n, population=f'd{K - j}', ploidy=2) for j, n in enumerate(far)]
    ts = msprime.sim_ancestry(samples=samples, demography=dem, sequence_length=550000, recombination_rate=r * (1 - Fi), random_seed=seed, discrete_genome=True)
    ts = msprime.sim_mutations(ts, rate=mu, model=msprime.BinaryMutationModel(), random_seed=seed + 1, discrete_genome=True)
    G = ts.genotype_matrix().astype(np.int8); pos = ts.tables.sites.position.astype(np.int64)
    ibd = rng.random(ts.num_individuals) < Fi
    for i in np.where(ibd)[0]: G[:, 2 * i + 1] = G[:, 2 * i]
    keep = G.any(1) & ~G.all(1); G, pos = G[keep], pos[keep]
    pops = np.array([ts.node(ts.individual(i).nodes[0]).population for i in range(ts.num_individuals)])
    ind_index = {0: list(np.where(pops == 0)[0])}
    for j in range(len(far)): ind_index[K - j] = list(np.where(pops == K - j)[0])
    params = dict(region=region, model=RND + '_neutral_calibration', seed=int(seed), K=K, Nc=Nc, Nold=Nold, tchange=tch, T=T, frac=frac, F=F, b=b,
                  Nd=Nd, Nm=Nm, m=m, mu=mu, r=r, selfing=sig, Fis_target=Fi, n_ibd=int(ibd.sum()), n_sites=int(len(pos)),
                  ind_index={str(k): [int(x) for x in v] for k, v in ind_index.items()})
    np.savez_compressed(f'{OUT}/{region}_t{task:03d}_r{rep:02d}.npz', pos=pos, G=G, params=json.dumps(params))
    print(region, task, rep, len(pos), flush=True)
