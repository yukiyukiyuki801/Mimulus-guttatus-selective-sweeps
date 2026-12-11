#!/usr/bin/env python3
"""Q7b (23 Nov 2026): one simulated sweep + Relate dating, under a pair's FSC point history.

1. Draw s, mu, r from the structured-SLiM library priors; fixation age tau from the focal group's library range (or 0-5000 for the
   older-sweep sensitivity class). Plan the onset so the sweep is expected to fix tau generations before the present.
2. Neutral history at onset: msprime coalescent of BOTH groups (whole populations at onset, Q-scaled), FSC sizes/migration/split,
   neutral mutations with known origin times (SLiM mutation model so SLiM can pick one up).
3. Selected allele: PRE_STANDING = a variant that arose BEFORE the split; POST_STANDING = one that arose after the split; both at
   focal-group frequency in (0, 0.05] in the central 50 kb; DENOVO = new copy in the focal group at onset. Forward SLiM (sweep.slim),
   restart from onset if lost; sampling TAU ticks after first fixation in the focal group (fixation-anchored sampling; the realized
   shift of the present relative to the plan is recorded and every truth age uses the realized timeline).
4. Neutral mutations after onset are overlaid; real sample sizes are drawn; true phase and true ancestral states; a real callability
   mask donor; Relate exactly as the real pair pipeline (mu 1.5e-8, constant 4 cM/Mb, -N = FSC NROOT haploid, pooled
   EstimatePopulationSize 10 iterations, SampleBranchLengths 200/burn 100/thin 2, 100 uniform within-branch draws, carrier rule).
5. Dated markers: true selected site, max-Hudson-FST SNP in the central 50 kb, native default top1 iSAFE (recipe).
Arg: case id."""
import json, math, os, re, shutil, subprocess, sys, csv, gzip, time
from pathlib import Path
import numpy as np, msprime, pyslim, tskit, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import q7b_common as C
sys.path.insert(0, str(C.SS / 'hardsoft_colonization_hypotheses_20261112/software')); import c4b_common as Cc
sys.path.insert(0, str(C.B / 'tools/iSAFE_candidate_localization')); from isafe.isafeclass import iSafeClass

cid = int(sys.argv[1]); case = json.load(open(C.ROOT / 'design/cases.json'))[cid]
OUTJ = C.ROOT / f'results/runs/case_{cid:05d}.json'
if OUTJ.exists(): sys.exit(0)
pair = C.PAIRS[case['pair']]; h = C.history(pair['par']); split = h['split']; Q = C.Q; L = C.L
focal = 0 if case['focal'] == 'anc' else 1; group = pair['anc'] if focal == 0 else pair['der']
nsamp = [pair['n_anc'], pair['n_der']]
rng = np.random.default_rng(case['seed'])
s = float(np.exp(rng.uniform(*np.log(C.S_LOG_UNIFORM))))
mu = float(rng.uniform(*C.MU_UNIFORM))
while True:
    r = float(rng.exponential(C.R_EXP_SCALE))
    if r <= C.R_CAP: break
fixmax = 5000.0 if case['cls'] == 'PRE_STANDING_OLDFIX' else C.FIXMAX[group]
tau_ticks = int(rng.integers(0, int(math.floor(fixmax / Q)) + 1))
W = Path('/tmp') / f'q7b_{os.environ.get("SLURM_JOB_ID", "x")}_case_{cid:05d}'; shutil.rmtree(W, ignore_errors=True); W.mkdir(parents=True)  # node-local /tmp (GPFS quota full; Relate cannot delete its chunk dirs on VAST scratch, 24 Nov 2026)
rec = dict(case=case, group=group, s=s, mu=mu, r=r, fixmax_generations=fixmax, tau_ticks=tau_ticks, Q=Q, fsc_split=split, attempts=[])
t0 = time.time()


def snapshot(t_on_g, seed):
    """Whole populations of both groups at t_on_g generations before the planned present (Q-scaled msprime)."""
    n0, n1, M = C.state_at(h, t_on_g)
    dem = msprime.Demography()
    dem.add_population(name='anc', initial_size=max(n0 / 2 / Q, 1)); dem.add_population(name='der', initial_size=max(n1 / 2 / Q, 1))
    dem.set_migration_rate('anc', 'der', min(M[0][1] * Q, 1)); dem.set_migration_rate('der', 'anc', min(M[1][0] * Q, 1))
    for a, b, e0, e1, Me in h['epochs']:
        if a > t_on_g:
            tt = (a - t_on_g) / Q
            dem.add_population_parameters_change(tt, initial_size=e0 / 2 / Q, population='anc')
            dem.add_population_parameters_change(tt, initial_size=e1 / 2 / Q, population='der')
            dem.add_migration_rate_change(tt, rate=min(Me[0][1] * Q, 1), source='anc', dest='der')
            dem.add_migration_rate_change(tt, rate=min(Me[1][0] * Q, 1), source='der', dest='anc')
    ts_ = (split - t_on_g) / Q
    dem.add_mass_migration(ts_, source='der', dest='anc', proportion=1.0)
    dem.add_population_parameters_change(ts_, initial_size=h['root_hap'] / 2 / Q, population='anc')
    dem.add_migration_rate_change(ts_, rate=0, source='anc', dest='der'); dem.add_migration_rate_change(ts_, rate=0, source='der', dest='anc')
    dem.sort_events()
    na, nd = int(round(n0 / 2 / Q)), int(round(n1 / 2 / Q))
    na, nd = max(na, nsamp[0]), max(nd, nsamp[1])
    ts = msprime.sim_ancestry(samples={'anc': na, 'der': nd}, demography=dem, sequence_length=L, recombination_rate=min(r * Q, .5),
                              random_seed=seed, ploidy=2)
    ts = msprime.sim_mutations(ts, rate=mu * Q, model=msprime.SLiMMutationModel(type=0), random_seed=seed + 1)
    ts = pyslim.annotate(ts, model_type='WF', tick=1, stage='late')
    return ts, na, nd


def write_schedule(path, P, maxt):
    rows, last = [], None
    for k in range(2, maxt + 2):
        tg = max(0, P - k) * Q
        n0, n1, M = C.state_at(h, tg)
        v = (k, max(int(round(n0 / 2 / Q)), nsamp[0]), max(int(round(n1 / 2 / Q)), nsamp[1]), min(M[0][1] * Q, .99), min(M[1][0] * Q, .99))
        if last is None or v[1:] != last[1:]: rows.append(v); last = v
    open(path, 'w').write(''.join(f'{a} {b} {c} {d!r} {e!r}\n' for a, b, c, d, e in rows))


result = None
for att in range(int(os.environ.get('Q7B_MAXATT', 8))):
    seed = int(case['seed'] % 2_000_000_000) + 1 + att * 7919
    nfoc = C.state_at(h, 0)[focal] / 2
    p0 = 1 / (2 * nfoc) if case['cls'] == 'DENOVO' else 0.01
    t_det = (1 / s) * math.log((2 * nfoc - 1) * (1 - p0) / p0)
    t_on_ticks = max(1, int(round((tau_ticks * Q + t_det) / Q))); t_on_g = t_on_ticks * Q
    a = dict(attempt=att, seed=seed, t_on_generations=t_on_g)
    if t_on_g >= split: a['status'] = 'onset_before_split'; rec['attempts'].append(a); continue
    snap, na, nd = snapshot(t_on_g, seed); a.update(onset_N_anc=na, onset_N_der=nd)
    sel_id, pos = -1, int(rng.integers(*C.CENTRAL))
    if case['cls'] != 'DENOVO':
        fnodes = snap.samples(population=focal); want_pre = case['cls'].startswith('PRE')
        el = []
        for v in snap.variants(samples=fnodes, left=C.CENTRAL[0], right=C.CENTRAL[1]):
            if len(v.site.mutations) != 1: continue
            f = float(v.genotypes.mean())
            if not (0 < f <= C.F0_MAX): continue
            m = v.site.mutations[0]; age_g = t_on_g + m.time * Q
            if (age_g > split) == want_pre: el.append((int(m.derived_state), int(v.site.position), f, age_g, int(v.site.id)))
        onodes = snap.samples(population=1 - focal); keep_el = []
        if el:
            ids = {e[4] for e in el}
            for v in snap.variants(samples=onodes, left=C.CENTRAL[0], right=C.CENTRAL[1]):
                if v.site.id in ids:
                    fo = float(v.genotypes.mean())
                    if fo <= C.OTHER_MAX: keep_el.append(next(e for e in el if e[4] == v.site.id)[:4] + (fo,))
        a['eligible_focal_only'] = len(el); el = keep_el
        a['eligible_variants'] = len(el)
        if not el: a['status'] = 'no_eligible_standing_variant'; rec['attempts'].append(a); continue
        sel_id, pos, f0, age0, fother0 = el[int(rng.integers(len(el)))]
        a.update(sel_mutation_id=sel_id, f0=f0, f0_other_group=fother0, sel_age_at_onset_planned_generations=age0)
    P = 1 + t_on_ticks; maxt = P + 3 * t_on_ticks + 50
    tin, tout, tmp, sch = W / f'in{att}.trees', W / f'out{att}.trees', W / f'tmp{att}.trees', W / f'sched{att}.txt'
    snap.dump(str(tin)); write_schedule(sch, P, maxt + 1)
    d = dict(TS_IN=f'"{tin}"', TMP=f'"{tmp}"', TS_OUT=f'"{tout}"', SCHED=f'"{sch}"', MODE='"denovo"' if case['cls'] == 'DENOVO' else '"standing"',
             SEL_ID=sel_id, POS=pos, SEL=2 * s * Q, FOCAL=focal, TAU=tau_ticks, MAXT=maxt, MAXRESTART=2000, L=L, RREC=min(r * Q, .5))
    cmd = [str(C.SLIM), '-s', str(seed)] + sum([['-d', f'{k}={v}'] for k, v in d.items()], []) + [str(C.ROOT / 'software/sweep.slim')]
    ts0 = time.time(); pr = subprocess.run(cmd, capture_output=True, text=True, timeout=20 * 3600)
    a['slim_seconds'] = time.time() - ts0
    if pr.returncode != 0: a['status'] = 'slim_error'; a['stderr'] = pr.stderr[-2000:]; rec['attempts'].append(a); raise SystemExit(pr.stderr[-2000:])
    if not tout.exists(): a['stdout_tail'] = pr.stdout[-1500:]; a['stderr_tail'] = pr.stderr[-1500:]; a['status'] = 'slim_failed_' + (open(str(tout) + '.failed').read() if os.path.exists(str(tout) + '.failed') else 'unknown'); rec['attempts'].append(a); continue
    a['status'] = 'ok'; rec['attempts'].append(a); result = (tout, P, t_on_ticks, sel_id, pos); break
if result is None:
    rec['status'] = 'simulation_not_obtained'; json.dump(rec, open(OUTJ, 'w'), indent=1)
    if not os.environ.get('Q7B_KEEP'): shutil.rmtree(W, ignore_errors=True)
    sys.exit(0)

tout, P, t_on_ticks, sel_id, pos = result
ts = tskit.load(str(tout)); md = ts.metadata['SLiM']['user_metadata']
E = int(md['end_tick'][0]); F = int(md['fix_tick'][0]); delta = E - P
realized_split = split + delta * Q
truth = dict(end_tick=E, fix_tick=F, planned_present_tick=P, present_shift_generations=delta * Q, realized_split_generations=realized_split,
             onset_age_generations=(E - 1) * Q, fixation_age_generations=(E - F) * Q, restarts=int(md['restarts'][0]), timeouts=int(md['timeouts'][0]),
             focal_freq_end=float(md['focal_freq_end'][0]), other_freq_end=float(md['other_freq_end'][0]))
# neutral mutations after onset (the snapshot already holds all older ones)
ts = msprime.sim_mutations(ts, rate=mu * Q, start_time=0, end_time=E - 1, keep=True,
                           model=msprime.SLiMMutationModel(type=0, next_id=10 ** 9), random_seed=int(case['seed'] % 2_000_000_000) + 99)
alive = pyslim.individuals_alive_at(ts, 0)
srng = np.random.default_rng(case['seed'] + 31); nodes = []
for pop in (0, 1):
    ids = [i for i in alive if ts.individual(i).population == pop]
    pick = srng.choice(ids, nsamp[pop], replace=False)
    nodes += [n for i in pick for n in ts.individual(i).nodes]
sts = ts.simplify(samples=nodes, keep_input_roots=False)
md_sel = int(md['sel_position'][0]); sel_true_age_any = None; pos_l, hap_l, age_l, issel = [], [], [], []
truth_sel_site_mutations = None
for v in sts.variants():
    if int(v.site.position) == md_sel:
        truth_sel_site_mutations = len(v.site.mutations); sel_true_age_any = max(float(m.time) for m in v.site.mutations) * Q
    if len(v.site.mutations) != 1: continue
    g = v.genotypes
    if g.min() == g.max(): continue
    m = v.site.mutations[0]
    pos_l.append(int(v.site.position)); hap_l.append(g.astype(np.int8)); age_l.append(float(m.time) * Q)
    issel.append(int(v.site.position) == md_sel)
pos_a = np.array(pos_l); H = np.array(hap_l); age_a = np.array(age_l); issel = np.array(issel)
na2 = 2 * nsamp[0]
sel_rows = np.flatnonzero(issel)
truth['selected_site_segregating_in_sample'] = bool(len(sel_rows)); truth['mutations_at_selected_site'] = truth_sel_site_mutations
sel_pos = int(pos_a[sel_rows[0]]) if len(sel_rows) else int(md['sel_position'][0])
truth['selected_position'] = sel_pos
truth['selected_true_age_generations'] = float(age_a[sel_rows[0]]) if len(sel_rows) else sel_true_age_any
truth['selected_origin'] = (None if truth['selected_true_age_generations'] is None else ('pre' if truth['selected_true_age_generations'] > realized_split else 'post'))
# callability mask donor (derived group of the pair, as in Q7)
dr = np.random.default_rng(case['seed'] + 71); dl = Cc.donors(pair['der']); dn = dl[int(dr.integers(len(dl)))]
with np.load(dn['path']) as q: mask = np.unpackbits(q['callable_mask_packed'])[:L].astype(bool)
mask = mask.copy(); mask[sel_pos] = True
keep = mask[pos_a]; pp, hh, aa, ss_ = pos_a[keep], H[keep], age_a[keep], issel[keep]
rec.update(status='simulated', truth=truth, n_snps=int(len(pp)), callable_bp=int(mask.sum()), donor=os.path.basename(dn['path']), targets=[])

# markers
fa, fd = hh[:, :na2].mean(1), hh[:, na2:].mean(1); n1, n2 = na2, hh.shape[1] - na2
num = (fa - fd) ** 2 - fa * (1 - fa) / (n1 - 1) - fd * (1 - fd) / (n2 - 1); den = fa * (1 - fd) + fd * (1 - fa)
fst = np.divide(num, den, out=np.full(len(pp), np.nan), where=den > 0)
cen = np.flatnonzero((pp >= C.CENTRAL[0]) & (pp < C.CENTRAL[1]) & np.isfinite(fst))
tg = []
if sel_pos in set(pp.tolist()): tg.append(('selected_site', sel_pos))
else: rec['targets'].append(dict(kind='selected_site', position0=sel_pos, status='not_segregating_in_sample'))
rec['markers'] = 'selected SNP only (user 24 Nov 2026); iSAFE and max-FST markers dropped'
# Relate (real-data settings)
w = W / 'relate'; w.mkdir()
def sh(args, log):
    with open(w / log, 'a') as f: rr = subprocess.run([str(x) for x in args], cwd=w, stdout=f, stderr=subprocess.STDOUT)
    if rr.returncode: raise SystemExit(f'failed {args[0]} see {w}/{log}')
names = [f'a{i}' for i in range(nsamp[0])] + [f'd{i}' for i in range(nsamp[1])]
with open(w / 's.haps', 'w') as f:
    for p, x in zip(pp, hh): f.write(f'1 snp{p + 1} {p + 1} A T ' + ' '.join(map(str, x)) + '\n')
open(w / 's.sample', 'w').write('ID_1 ID_2 missing\n0 0 0\n' + ''.join(f'{n} {n} 0\n' for n in names))
cs = np.r_[0, np.cumsum(mask)]; dist = np.maximum(np.diff(cs[np.r_[pp, L]]), 1)
open(w / 's.dist', 'w').write('#pos dist\n' + ''.join(f'{p + 1} {dd}\n' for p, dd in zip(pp, dist)))
rr_ = C.RELATE_R; open(w / 's.map', 'w').write(f'pos COMBINED_rate Genetic_Map\n1 {rr_ * 1e8} 0\n{L} {rr_ * 1e8} {(L - 1) * rr_ * 100}\n')
open(w / 'pooled.poplabels', 'w').write('sample population group sex\n' + ''.join(f'{n} Pool Pool NA\n' for n in names))
rmu = C.RELATE_MU; rseed = case['seed'] % 2147483000 + 7
sh([C.RELATE / 'bin/Relate', '--mode', 'All', '--haps', 's.haps', '--sample', 's.sample', '--map', 's.map', '--dist', 's.dist', '-m', rmu,
    '-N', pair['NROOT_hap'], '-o', 'raw', '--seed', rseed], 'relate.log')
# Branch lengths under the pair's fixed genome-wide neutral coalescence rates (q7b_neutral.py), as the real pipeline dates markers
# under genome-wide pooled rates; not re-estimated from this single swept region.
coal = C.ROOT / f"design/neutral_coal_{case['pair']}.coal"; shutil.copy(coal, w / 'pop.coal')
sh([C.RELATE / 'bin/RelateCoalescentRate', '--mode', 'ReEstimateBranchLengths', '--coal', 'pop.coal', '--dist', 's.dist', '-m', rmu,
    '-i', 'raw', '-o', 'pop', '--seed', rseed], 'reestimate.log')
shutil.copy(w / 's.dist', w / 'pop.dist')
def opent(p): return gzip.open(str(p) + '.gz', 'rt') if not os.path.exists(p) and os.path.exists(str(p) + '.gz') else open(p)
with opent(w / 'pop.mut') as f: mut = {int(q['pos_of_snp']): q for q in csv.DictReader(f, delimiter=';')}
def newick_branch(text, carriers):   # verbatim logic from native_workflow.newick_branch (as Q7)
    tokens = re.findall(r'\(|\)|,|:|;|[^\s(),:;]+', text); at = 0; nodes = []
    def parse():
        nonlocal at
        children = []; label = None
        if tokens[at] == '(':
            at += 1; children = [parse()]
            while tokens[at] == ',': at += 1; children.append(parse())
            assert tokens[at] == ')'; at += 1
            if tokens[at] not in [':', ',', ')', ';']: label = tokens[at]; at += 1
        else: label = tokens[at]; at += 1
        length = 0.
        if tokens[at] == ':': at += 1; length = float(tokens[at]); at += 1
        ids = frozenset().union(*(nodes[j]['ids'] for j in children)) if children else frozenset([int(label)])
        height = max((nodes[j]['height'] + nodes[j]['length'] for j in children), default=0.)
        idx = len(nodes); nodes.append(dict(children=children, length=length, ids=ids, height=height)); return idx
    root = parse(); assert tokens[at] == ';'; matches = [j for j, n in enumerate(nodes) if n['ids'] == frozenset(carriers)]
    if len(matches) != 1: return None
    j = matches[0]
    if j == root: return None
    parent = next(n for n in nodes if j in n['children']); return nodes[j]['height'], parent['height']
seen = set()
for kind, p in tg:
    t = dict(kind=kind, position0=int(p)); i = int(np.flatnonzero(pp == p)[0]); car = np.flatnonzero(hh[i] == 1)
    t.update(freq_anc=float(fa[i]), freq_der=float(fd[i]), freq_focal=float(fa[i] if focal == 0 else fd[i]), freq_other=float(fd[i] if focal == 0 else fa[i]),
             hudson_fst=float(fst[i]) if np.isfinite(fst[i]) else None, is_selected_site=bool(p == sel_pos), true_age_generations=float(aa[i]))
    t['true_origin'] = 'pre' if aa[i] > realized_split else 'post'
    q = mut.get(p + 1)
    okm = bool(q is not None and q['is_not_mapping'] == '0' and q['is_flipped'] == '0' and re.fullmatch(r'\d+', q['branch_indices'].strip()) is not None)
    t['mapping_ok'] = okm
    if okm:
        sseed = (rseed + p) % 2147483646 + 1; pre = f'samp_{p + 1}'
        if p not in seen:
            sh(['bash', C.RELATE / 'scripts/SampleBranchLengths/SampleBranchLengths.sh', '-i', 'pop', '-o', pre, '-m', rmu, '--coal', 'pop.coal', '--format', 'n',
                '--num_samples', 200, '--first_bp', p + 1, '--last_bp', p + 1, '--seed', sseed], 'sample.log'); seen.add(p)
        site = [l.split()[1] for l in open(w / f'{pre}.sites') if l.split()[0] == str(p + 1)]
        rcar = np.array([k for k, c in enumerate(site[0]) if c == 'T']) if site else np.array([], int)
        t['relate_carriers_match_data'] = bool(site and np.array_equal(rcar, car))
        lines = [l for l in open(w / f'{pre}.newick') if not l.startswith('#')]
        def draws(carriers, salt):
            bounds = []
            for j, line in enumerate(lines):
                if j < 100 or (j - 100) % 2: continue
                b = newick_branch(line.rstrip().split('\t')[-1], carriers)
                if b is None: return None
                bounds.append(b)
            if len(bounds) != 50: return None
            b = np.array(bounds); return (b[:, 0, None] + np.diff(b, axis=1) * np.random.default_rng(sseed + salt).random((50, 100))).ravel()
        for lab, carriers, salt in [('', car if t['relate_carriers_match_data'] else None, 1), ('relbranch_', rcar if len(rcar) else None, 2)]:
            dr_ = draws(carriers, salt) if carriers is not None else None
            if dr_ is not None:
                t.update({f'{lab}age_median': float(np.median(dr_)), f'{lab}age_lower95': float(np.quantile(dr_, .025)), f'{lab}age_upper95': float(np.quantile(dr_, .975))})
        t['status'] = 'dated' if 'age_median' in t else ('carrier_mismatch_missing' if 'relbranch_age_median' in t else 'no_draws')
    else: t['status'] = 'unmapped_or_flipped'
    rec['targets'].append(t)
rec['seconds'] = time.time() - t0
json.dump(rec, open(OUTJ, 'w'), indent=1)
if not os.environ.get('Q7B_KEEP'): shutil.rmtree(W, ignore_errors=True)
print(json.dumps({k: rec[k] for k in ['status', 'truth', 'n_snps', 'seconds']})[:800])
