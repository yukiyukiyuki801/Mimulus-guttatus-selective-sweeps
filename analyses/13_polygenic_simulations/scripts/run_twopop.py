#!/usr/bin/env python3
"""Tier 1: polygenic adaptation in a two-population (ancestral / derived) model with no local
structure, following Stetter, Thornton & Ross-Ibarra 2018 (PLoS Genet 14:e1007794) adapted to Mimulus.

Demography: the selected FSC joint history of each pair, read directly from the FSC .par file (North IM_N3, South SC_N3): haploid sizes
(-> diploids = N/2), split time, all size epochs and the fitted migration matrices and their switch times (FSC matrices are backward
rates = SLiM forward parental-origin fractions). Migration is kept because the South SC_N3 derived population spends 245,787-651,328
generations at 2,620 haploid copies and only migration restores its diversity; in SLiM WF it adds negligible run time.
Founder treatment rescales only the derived bottleneck epoch (North ND1 4,381-8,127 gen; South ND2 245,787-651,328 gen): none = larger
adjacent epoch, weak = x4, fit = x1, strong = x0.25.
Trait (Stetter): additive, effects ~ Normal(0, sigma); genome = 20 unlinked 50-kb loci (r = 0.5 between loci, 4e-8/bp within), trait
mutations at qfrac x mu = 0.1 x 1.5e-8 per bp per generation (no neutral sites in Tier 1). Gaussian stabilizing selection
w = exp(-(z - theta)^2 / (2 Vs)), Vs = 1. Burn-in burn_N x N_root generations at theta = 0. Optimum shift at T_on generations before
present in BOTH populations: theta_anc = S_anc x SD0, theta_der = S_der x SD0, SD0 = root genetic SD at the end of burn-in.
Scaling Q (default 20): sizes / Q, times / Q, mutation, recombination (within loci) and migration x Q, Vs / Q. No selfing.
Truth per responding allele (positive effect, sample frequency >= 0.5 and >= 0.25 above its onset frequency in that population): origin
(standing = present in that population at onset; else new), onset frequency, sample frequency, and genealogical lineages: sampled
carriers traced back to the onset generation (whole population remembered at onset); soft if >= 2 onset lineages each carry >= 5% of
sampled copies (also effective lineage number 1/sum q^2). New mutations have one origin (hard).
Args: treatment_id replicate. Treatments: design/treatments.json. Outputs results/<treatment>/rep_XXX.{json,tsv}."""
import json, os, sys, subprocess, time, math, re
import numpy as np, pandas as pd, tskit, pyslim
ME = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/polygenic_twopop_fsc_20261129'
B = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4'
SLIM = f'{B}/tools/slim_origin_env/bin/slim'
PAR = {'north': f'{B}/fsc_north_reoptimization_20261109/results/models/IM_N3/best_joint_MLE.par',
       'south': os.environ.get('TP_PAR_SOUTH', f'{B}/fsc_south_reoptimization_20261110/results/models/SC_N3/best_joint_MLE.par')}   # TP_PAR_SOUTH: alternative FSC finalist (5 Dec 2026 check)
NSAMP = {'north': (18, 28), 'south': (23, 22)}          # empirical diploids: ancestral, derived
BOTTLENECK = {'north': 'ND1', 'south': 'ND2'}

def parse_par(p):
    L = [l.strip() for l in open(p) if l.strip() and not l.startswith('//')]
    cur = [float(L[1]), float(L[2])]; nmat = int(L[7]); mats = []; i = 8
    for _ in range(nmat): mats.append([[float(x) for x in L[i].split()], [float(x) for x in L[i + 1].split()]]); i += 2
    nev = int(L[i].split()[0]); ev = []
    for l in L[i + 1:i + 1 + nev]:
        a = l.split(); ev.append(dict(t=float(a[0]), src=int(a[1]), sink=int(a[2]), mig=float(a[3]), size=float(a[4]), mat=a[6]))
    return cur, mats, sorted(ev, key=lambda e: e['t'])

def main():
    tid, rep = sys.argv[1], int(sys.argv[2])
    T = json.load(open(f'{ME}/design/treatments.json'))[tid]
    out = f'{ME}/results/{tid}'; os.makedirs(out, exist_ok=True); dest = f'{out}/rep_{rep:03d}.json'
    if os.path.exists(dest): return
    clade = T['clade']; Q = T.get('Q', 20); seed = 2026112900 + 7919 * rep + {'north': 0, 'south': 500000}[clade]
    rng = np.random.default_rng(seed)
    cur, mats, ev = parse_par(PAR[clade])
    # --- epochs: sizes (haploid) of deme 0 (anc) and deme 1 (der) as a function of time ago
    split = [e for e in ev if e['src'] == 1 and e['sink'] == 0 and e['mig'] == 1][0]
    resz = [e for e in ev if e['src'] == e['sink'] and e['mig'] == 0 and e['size'] > 1]
    msw = [e for e in ev if e['src'] == 0 and e['sink'] == 0 and e['size'] == 1 and e['mat'] != 'keep']   # matrix switches
    # derived epochs list (forward order) to apply founder treatment
    der_times = sorted([e for e in resz if e['src'] == 1], key=lambda e: -e['t'])   # oldest first
    # forward: from split to der_times[0].t size = split-time size of deme1 (= size set by the oldest deme-1 resize event)
    # FSC backward: deme1 size is cur[1] at t=0; event at t changes it (going back) to e.size. So forward epochs:
    fwd = []   # (t_start_ago, t_end_ago, size)
    bounds = [split['t']] + [e['t'] for e in der_times] + [0.0]
    sizes = [e['size'] for e in der_times] + [cur[1]]
    for k in range(len(sizes)): fwd.append([bounds[k], bounds[k + 1], sizes[k]])
    names = {'north': ['ND2', 'ND1', 'ND0'], 'south': ['ND2', 'ND1', 'ND0']}[clade]
    bi = names.index(BOTTLENECK[clade])
    nb = fwd[bi][2]; adj = max(fwd[j][2] for j in (bi - 1, bi + 1) if 0 <= j < len(fwd))
    fwd[bi][2] = {'none': adj, 'weak': nb * 4, 'fit': nb, 'strong': nb * 0.25}[T['founder']]
    anc_times = sorted([e for e in resz if e['src'] == 0], key=lambda e: -e['t'])
    abounds = [split['t']] + [e['t'] for e in anc_times] + [0.0]; asizes = [e['size'] for e in anc_times] + [cur[0]]
    afwd = [[abounds[k], abounds[k + 1], asizes[k]] for k in range(len(asizes))]
    # migration matrices forward: matrix index active between switch times (backward: matrix0 from 0 to first switch, ...)
    sw = sorted(msw, key=lambda e: e['t']); mb = [0.0] + [e['t'] for e in sw] + [split['t']]; midx = [0] + [int(e['mat']) for e in sw]
    mfwd = [[mb[k + 1], mb[k], mats[midx[k]]] for k in range(len(midx))]     # (start_ago, end_ago, matrix)
    if T.get('migration', True) is False: mfwd = [[m[0], m[1], [[0, 0], [0, 0]]] for m in mfwd]
    nroot = split['size']
    dip = lambda nhap: max(4, int(round(nhap / 2 / Q)))
    NR = dip(nroot); burn = int(round(T['burn_N'] * NR)); present = burn + int(round(split['t'] / Q)) + 1
    tick = lambda ago: present - int(round(ago / Q))
    t_on = tick(T['T_on'])
    # --- SLiM script
    nloc, Lb = 20, 50000; G = nloc * Lb
    ends, rates = [], []
    for k in range(nloc):
        ends.append(k * Lb + Lb - 1); rates.append(min(0.5, 4e-8 * Q))
        if k < nloc - 1: ends.append(k * Lb + Lb); rates.append(0.5)
    ev_code = []
    ev_code.append(f'{tick(split["t"])} early() {{ sim.addSubpopSplit("p2", {dip(fwd[0][2])}, p1); p1.setSubpopulationSize({dip(afwd[0][2])}); }}')
    for k in range(1, len(fwd)): ev_code.append(f'{tick(fwd[k][0])} early() {{ p2.setSubpopulationSize({dip(fwd[k][2])}); }}')
    for k in range(1, len(afwd)):
        tk = tick(afwd[k][0])
        if tk < present: ev_code.append(f'{tk} early() {{ p1.setSubpopulationSize({dip(afwd[k][2])}); }}')
    for s0, s1, M in mfwd:
        tk = max(tick(s0), tick(split['t']) + 1)
        a, d = min(0.25, M[0][1] * Q), min(0.25, M[1][0] * Q)
        ev_code.append(f'{tk} early() {{ p1.setMigrationRates(p2, {a}); p2.setMigrationRates(p1, {d}); }}')
    slim = f'''initialize() {{
  setSeed({seed % (2**31 - 1) + 1});
  initializeTreeSeq();
  initializeMutationType("m2", 0.5, "n", 0.0, {T['sigma']});
  m2.convertToSubstitution = F;
  initializeGenomicElementType("g1", m2, 1.0);
  initializeGenomicElement(g1, 0, {G - 1});
  initializeMutationRate({T['qfrac'] * 1.5e-8 * Q});
  initializeRecombinationRate(c({','.join(map(str, rates))}), c({','.join(map(str, ends))}));
  defineGlobal("THETA", c(0.0, 0.0, 0.0)); defineGlobal("SD0", 0.0);
}}
1 early() {{ sim.addSubpop("p1", {NR}); }}
{chr(10).join(ev_code)}
{burn} late() {{ z = p1.individuals.sumOfMutationsOfType(m2); defineGlobal("SD0", sd(z)); catn("BURN " + sim.cycle + " meanz " + mean(z) + " sd " + SD0 + " seg " + size(sim.mutationsOfType(m2))); }}
{t_on} early() {{
  THETA[1] = {T['S_anc']} * SD0; THETA[2] = {T['S_der']} * SD0;
  sim.treeSeqRememberIndividuals(sim.subpopulations.individuals, permanent=T);
  muts = sim.mutationsOfType(m2); l = "id\\tfreq_onset_anc\\tfreq_onset_der";
  fa = sim.mutationFrequencies(p1, muts); fd = sim.mutationFrequencies(p2, muts);
  for (j in seqAlong(muts)) l = c(l, paste(c(muts[j].id, fa[j], fd[j]), sep="\\t"));
  writeFile("{{OUT}}.onset.tsv", l);
  for (sp in sim.subpopulations) {{ z = sp.individuals.sumOfMutationsOfType(m2); catn("ONSET " + sim.cycle + " pop " + sp.id + " meanz " + mean(z) + " sd " + sd(z) + " theta " + THETA[sp.id]); }}
}}
1: late() {{
  for (sp in sim.subpopulations) {{ z = sp.individuals.sumOfMutationsOfType(m2); d = z - THETA[sp.id]; sp.individuals.fitnessScaling = exp(-d * d / {2 * T['vs'] / Q}); }}
}}
{present} late() {{
  muts = sim.mutationsOfType(m2); l = "id\\tposition\\teffect\\torigin_tick\\torigin_pop\\tfreq_anc\\tfreq_der";
  fa = sim.mutationFrequencies(p1, muts); fd = sim.mutationFrequencies(p2, muts);
  for (j in seqAlong(muts)) if (fa[j] > 0 | fd[j] > 0) l = c(l, paste(c(muts[j].id, muts[j].position, muts[j].selectionCoeff, muts[j].originTick, muts[j].subpopID, fa[j], fd[j]), sep="\\t"));
  writeFile("{{OUT}}.final.tsv", l);
  for (sp in sim.subpopulations) {{ z = sp.individuals.sumOfMutationsOfType(m2); catn("END " + sim.cycle + " pop " + sp.id + " meanz " + mean(z) + " sd " + sd(z) + " theta " + THETA[sp.id] + " N " + sp.individualCount); }}
  sim.treeSeqOutput("{{OUT}}.trees"); sim.simulationFinished();
}}
'''
    tmp = os.environ.get('TMPDIR', '/tmp'); stem = f'{tmp}/tp_{tid}_{rep}_{os.getpid()}'
    slim = slim.replace('{OUT}', stem)
    open(stem + '.slim', 'w').write(slim)
    t0 = time.time(); res = subprocess.run([SLIM, '-l', '0', stem + '.slim'], capture_output=True, text=True); secs = time.time() - t0
    log = [l for l in res.stdout.splitlines() if l.startswith(('BURN', 'ONSET', 'END'))]
    P = dict(treatment=tid, rep=rep, seed=seed, Q=Q, clade=clade, burn_ticks=burn, present_tick=present, onset_tick=t_on, root_dip=NR,
             der_epochs=fwd, anc_epochs=afwd, migration=mfwd, slim_seconds=secs, log=log, **{k: v for k, v in T.items() if k != 'clade'})
    if res.returncode != 0 or not os.path.exists(stem + '.trees'):
        P['status'] = 'slim_error: ' + res.stderr[-500:]; json.dump(P, open(dest, 'w'), default=str); sys.exit(P['status'])
    on = pd.read_csv(stem + '.onset.tsv', sep='\t').set_index('id'); fin = pd.read_csv(stem + '.final.tsv', sep='\t')
    ts = tskit.load(stem + '.trees'); t_on_ago = present - t_on
    alive = pyslim.individuals_alive_at(ts, 0); ipop = np.array([ts.individual(i).population for i in alive])
    na, nd = NSAMP[clade]; samp = {1: rng.choice(alive[ipop == 1], na, replace=False), 2: rng.choice(alive[ipop == 2], nd, replace=False)}
    nodes = {k: np.array([n for i in v for n in ts.individual(i).nodes]) for k, v in samp.items()}
    sitepos = {}
    for m in ts.mutations():
        for sid in [int(x) for x in m.derived_state.split(',')]: sitepos.setdefault(sid, int(ts.site(m.site).position))
    rows = []
    sign = 1.0
    for pop, col, ocol in [(1, 'freq_anc', 'freq_onset_anc'), (2, 'freq_der', 'freq_onset_der')]:
        theta_sign = np.sign(T['S_anc'] if pop == 1 else T['S_der']) or 1.0
        cand = fin[(np.sign(fin.effect) == theta_sign) & (fin[col] > 0)].copy()
        if not len(cand): continue
        for r in cand.itertuples():
            f0 = float(on[ocol].get(r.id, 0.0)) if r.id in on.index else 0.0
            pos = sitepos.get(int(r.id), int(r.position)); tree = ts.at(pos)
            # carriers among sampled nodes
            site = [s for s in tree.sites() if int(s.position) == pos]
            carriers = []
            if site:
                hasm = set()
                for m in site[0].mutations:
                    if int(r.id) in [int(x) for x in m.derived_state.split(',')]:
                        for u in tree.nodes(m.node): hasm.add(u)
                carriers = [u for u in nodes[pop] if u in hasm]
            fs = len(carriers) / len(nodes[pop])
            if fs < 0.5 or fs - f0 < 0.25: continue
            lin = {}
            for u in carriers:
                v = u
                while ts.node(v).time < t_on_ago - 1e-9 and tree.parent(v) != tskit.NULL: v = tree.parent(v)
                lin[v] = lin.get(v, 0) + 1
            q = np.array(list(lin.values()), float) / len(carriers)
            standing = f0 > 0
            k5 = int((q >= .05).sum()) if standing else 1
            rows.append(dict(pop='anc' if pop == 1 else 'der', id=int(r.id), block=int(r.position // Lb), effect=float(r.effect), origin_tick=int(r.origin_tick),
                             origin_pop=int(r.origin_pop), standing=bool(standing), freq_onset=f0, freq_sample=fs, freq_pop=float(getattr(r, col)),
                             onset_lineages=len(lin) if standing else 1, lineages_ge5pct=k5, eff_lineages=float(1 / (q ** 2).sum()) if standing else 1.0,
                             true_type='soft' if k5 >= 2 else 'hard', complete=fs >= .95))
    R = pd.DataFrame(rows); R.to_csv(dest.replace('.json', '.tsv'), sep='\t', index=False)
    summ = {}
    for p in ['anc', 'der']:
        x = R[R['pop'] == p] if len(R) else R
        summ[p] = dict(n=int(len(x)), standing=int(x.standing.sum()) if len(x) else 0, soft=int((x.true_type == 'soft').sum()) if len(x) else 0,
                       complete=int(x.complete.sum()) if len(x) else 0)
    P.update(status='ok', total_seconds=time.time() - t0, summary=summ)
    json.dump(P, open(dest, 'w'), default=str)
    for e in ('.slim', '.trees', '.onset.tsv', '.final.tsv'):
        try: os.remove(stem + e)
        except FileNotFoundError: pass
    print(json.dumps({k: P[k] for k in ['treatment', 'rep', 'slim_seconds', 'log', 'summary']}, default=str))

if __name__ == '__main__': main()
