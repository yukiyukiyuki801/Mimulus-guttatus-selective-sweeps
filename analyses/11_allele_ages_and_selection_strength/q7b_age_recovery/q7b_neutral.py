#!/usr/bin/env python3
"""Q7b neutral 'genome' for the pooled coalescence-rate file (user decision 24 Nov 2026).

The real pipeline estimates pooled coalescence rates genome-wide (EstimatePopulationSize over all 14 chromosomes) and then dates
each marker under those rates. The analogue here: per pair, 100 neutral 550-kb regions (55 Mb) simulated under the same FSC point
history (msprime, full scale, real sample sizes at present), each with mu/r drawn from the library priors, a real callability-mask
donor and true phase/polarity; Relate --mode All with real-data settings for each region; then ONE joint EstimatePopulationSize
across the 100 regions -> pair coal file. Sweep runs (q7b_run.py) then re-estimate branch lengths under this fixed file instead of
estimating rates from the single swept region.
Args: pair region_index (1..100) | pair estimate"""
import os, sys, subprocess, shutil, numpy as np, msprime
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import q7b_common as C
sys.path.insert(0, str(C.SS / 'hardsoft_colonization_hypotheses_20261112/software')); import c4b_common as Cc
pair = sys.argv[1]; P = C.PAIRS[pair]; h = C.history(P['par']); L = C.L
D = C.ROOT / f'work/neutral/{pair}'; D.mkdir(parents=True, exist_ok=True)
names = [f'a{i}' for i in range(P['n_anc'])] + [f'd{i}' for i in range(P['n_der'])]
def sh(args, cwd, log):
    with open(cwd / log, 'a') as f: r = subprocess.run([str(x) for x in args], cwd=cwd, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode: raise SystemExit(f'failed {args[0]} see {cwd}/{log}')
if sys.argv[2] == 'estimate':
    open(D / 'pooled.poplabels', 'w').write('sample population group sex\n' + ''.join(f'{n} Pool Pool NA\n' for n in names))
    sh(['bash', C.RELATE / 'scripts/EstimatePopulationSize/EstimatePopulationSize.sh', '-i', 'neut', '-o', 'neutpop', '-m', C.RELATE_MU,
        '--poplabels', 'pooled.poplabels', '--years_per_gen', 1, '--bins', '2,8,0.2', '--num_iter', 10, '--threads', 8, '--seed', 20261124,
        '--first_chr', 1, '--last_chr', 100, '--noplot'], D, 'estimate.log')
    shutil.copy(D / 'neutpop.coal', C.ROOT / f'design/neutral_coal_{pair}.coal'); print('done', pair); sys.exit(0)
k = int(sys.argv[2]); done = D / f'neut_chr{k}.anc'
if done.exists() or (D / f'neut_chr{k}.anc.gz').exists(): sys.exit(0)
seed = 20261124 + {'north': 0, 'coast': 1000, 'south': 2000}[pair] + k
rng = np.random.default_rng(seed)
mu = float(rng.uniform(*C.MU_UNIFORM))
while True:
    r = float(rng.exponential(C.R_EXP_SCALE))
    if r <= C.R_CAP: break
dem = msprime.Demography()
n0, n1, M = C.state_at(h, 0)
dem.add_population(name='anc', initial_size=n0 / 2); dem.add_population(name='der', initial_size=n1 / 2)
dem.set_migration_rate('anc', 'der', M[0][1]); dem.set_migration_rate('der', 'anc', M[1][0])
for a, b, e0, e1, Me in h['epochs']:
    if a > 0:
        dem.add_population_parameters_change(a, initial_size=e0 / 2, population='anc'); dem.add_population_parameters_change(a, initial_size=e1 / 2, population='der')
        dem.add_migration_rate_change(a, rate=Me[0][1], source='anc', dest='der'); dem.add_migration_rate_change(a, rate=Me[1][0], source='der', dest='anc')
dem.add_mass_migration(h['split'], source='der', dest='anc', proportion=1.0)
dem.add_population_parameters_change(h['split'], initial_size=h['root_hap'] / 2, population='anc')
dem.add_migration_rate_change(h['split'], rate=0, source='anc', dest='der'); dem.add_migration_rate_change(h['split'], rate=0, source='der', dest='anc')
dem.sort_events()
ts = msprime.sim_ancestry(samples={'anc': P['n_anc'], 'der': P['n_der']}, demography=dem, sequence_length=L, recombination_rate=r, random_seed=seed, ploidy=2)
ts = msprime.sim_mutations(ts, rate=mu, random_seed=seed + 1)
pos, hap = [], []
for v in ts.variants():
    if len(v.site.mutations) != 1: continue
    g = v.genotypes
    if g.min() == g.max(): continue
    pos.append(int(v.site.position)); hap.append(g)
pos = np.array(pos); H = np.array(hap)
dl = Cc.donors(P['der']); dn = dl[int(rng.integers(len(dl)))]
with np.load(dn['path']) as q: mask = np.unpackbits(q['callable_mask_packed'])[:L].astype(bool)
keep = mask[pos]; pp, hh = pos[keep], H[keep]
w = D / f'tmp{k}'; shutil.rmtree(w, ignore_errors=True); w.mkdir()
with open(w / 's.haps', 'w') as f:
    for p, x in zip(pp, hh): f.write(f'1 snp{p + 1} {p + 1} A T ' + ' '.join(map(str, x)) + '\n')
open(w / 's.sample', 'w').write('ID_1 ID_2 missing\n0 0 0\n' + ''.join(f'{n} {n} 0\n' for n in names))
cs = np.r_[0, np.cumsum(mask)]; dist = np.maximum(np.diff(cs[np.r_[pp, L]]), 1)
open(w / 's.dist', 'w').write('#pos dist\n' + ''.join(f'{p + 1} {dd}\n' for p, dd in zip(pp, dist)))
rr = C.RELATE_R; open(w / 's.map', 'w').write(f'pos COMBINED_rate Genetic_Map\n1 {rr * 1e8} 0\n{L} {rr * 1e8} {(L - 1) * rr * 100}\n')
sh([C.RELATE / 'bin/Relate', '--mode', 'All', '--haps', 's.haps', '--sample', 's.sample', '--map', 's.map', '--dist', 's.dist', '-m', C.RELATE_MU,
    '-N', P['NROOT_hap'], '-o', 'neut', '--seed', seed], w, 'relate.log')
for ext in ['anc', 'mut']: shutil.move(str(w / f'neut.{ext}'), str(D / f'neut_chr{k}.{ext}'))
shutil.copy(w / 's.dist', D / f'neut_chr{k}.dist')
shutil.rmtree(w, ignore_errors=True)
print('region', pair, k, 'snps', len(pp))
