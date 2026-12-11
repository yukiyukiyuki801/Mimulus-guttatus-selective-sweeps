#!/usr/bin/env python3
"""Tier 1 with shared branches. Same biology as run_twopop.py (see its docstring):
FSC two-population history with fitted migration, Stetter-style additive trait (20 unlinked 50-kb loci, Gaussian stabilizing
selection, Vs = 1), optimum shift in both populations at T_on generations ago, Q = 20, no selfing, true origin / lineage labels.
What changed: computation identical across treatments is run once per (clade, sigma, replicate) and saved:
  stage 1: burn-in (burn_N x N_root at theta = 0) and history up to the tick before the derived bottleneck starts  -> state1.trees
  stage 2: for each founder level (none/weak/fit/strong) from there to the tick before the shift                -> state2_<f>.trees
  stage 3: for each founder level x shift setting (S, pairing) from the shift to the present                    -> results
Each stage writes its state to work/ and is skipped if present (resumable after preemption / timeout). A replicate's 24 treatments
share the burn-in and pre-shift history, as in a common-garden design; replicates use independent seeds. Final tree sequences are
deleted only after the truth tables are written.
Args: clade sigma replicate. Outputs results/<treatment>/rep_XXX.{json,tsv} with treatment ids as in design/treatments.json."""
import json, os, re, sys, subprocess, time
import numpy as np, pandas as pd, tskit, pyslim
sys.path.insert(0, os.path.dirname(__file__))
from run_twopop import parse_par, PAR, NSAMP, BOTTLENECK, ME, SLIM
FOUNDERS_ALL = ['none', 'weak', 'fit', 'strong']; SHIFTS_ALL = [(S, p) for S in (2, 10) for p in ('eq', 'der5', 'anc5')]
# optional subsets: TP_FOUNDERS=fit ; TP_SHIFTS=0:eq (S = 0 is the no-shift control) or e.g. 2:eq,10:anc5
FOUNDERS = os.environ['TP_FOUNDERS'].split(',') if os.environ.get('TP_FOUNDERS') else FOUNDERS_ALL
SHIFTS = [(int(x.split(':')[0]), x.split(':')[1]) for x in os.environ['TP_SHIFTS'].split(',')] if os.environ.get('TP_SHIFTS') else SHIFTS_ALL
# broadened grid (2 Dec 2026): pairing 'aR' = derived shift S, ancestral shift R x S (R < 1: derived shifted more)
GRADUAL = os.environ.get('TP_GRADUAL', '') == '1'   # optimum moves linearly from T_on to the present instead of one step
WORKTEST = os.environ.get('TP_WORK_TEST', None)       # work-dir suffix (reuse saved states); default = TP_TEST
# Tier 2: TP_BLOCK=550000 gives 550-kb blocks with trait mutations only in the central 50 kb (diPloSHIC windows); TP_CLASSIFY=1 saves
# recapitated, neutral-overlaid sample genotypes per run for the frozen-classifier step (classify_tier2.py)
NLOC, VS, QFRAC = 20, 1.0, 0.1
LB = int(os.environ.get('TP_BLOCK', 50000)); CORE0, CORE1 = (LB - 50000) // 2, (LB - 50000) // 2 + 50000
CLASSIFY = os.environ.get('TP_CLASSIFY', '') == '1'
T_ON = int(os.environ.get('TP_TON', 8000))   # optimum-shift time, generations before present (8,000 main; 20,000 = LGM timing)
Q = int(os.environ.get('TP_Q', 20)); BURN_N = float(os.environ.get('TP_BURN_N', 4))   # env overrides only for pipeline tests
TEST = os.environ.get('TP_TEST', '')

def history(clade, founder):
    cur, mats, ev = parse_par(PAR[clade])
    split = [e for e in ev if e['src'] == 1 and e['sink'] == 0 and e['mig'] == 1][0]
    resz = [e for e in ev if e['src'] == e['sink'] and e['mig'] == 0 and e['size'] > 1]
    msw = sorted([e for e in ev if e['src'] == 0 and e['sink'] == 0 and e['size'] == 1 and e['mat'] != 'keep'], key=lambda e: e['t'])
    dt = sorted([e for e in resz if e['src'] == 1], key=lambda e: -e['t'])
    b = [split['t']] + [e['t'] for e in dt] + [0.0]; s = [e['size'] for e in dt] + [cur[1]]
    fwd = [[b[k], b[k + 1], s[k]] for k in range(len(s))]
    bi = ['ND2', 'ND1', 'ND0'].index(BOTTLENECK[clade]); nb = fwd[bi][2]
    adj = max(fwd[j][2] for j in (bi - 1, bi + 1) if 0 <= j < len(fwd))
    fwd[bi][2] = {'none': adj, 'weak': nb * 4, 'fit': nb, 'strong': nb * .25}[founder]
    at = sorted([e for e in resz if e['src'] == 0], key=lambda e: -e['t'])
    ab = [split['t']] + [e['t'] for e in at] + [0.0]; asz = [e['size'] for e in at] + [cur[0]]
    afwd = [[ab[k], ab[k + 1], asz[k]] for k in range(len(asz))]
    mb = [0.0] + [e['t'] for e in msw] + [split['t']]; mi = [0] + [int(e['mat']) for e in msw]
    mfwd = [[mb[k + 1], mb[k], mats[mi[k]]] for k in range(len(mi))]
    return split, fwd, afwd, mfwd, bi

def run(script, stem):
    open(stem + '.slim', 'w').write(script); t0 = time.time()
    r = subprocess.run([SLIM, '-l', '0', stem + '.slim'], capture_output=True, text=True)
    if r.returncode != 0: raise SystemExit('SLiM error ' + stem + ': ' + r.stderr[-800:])
    return r.stdout, time.time() - t0

def main():
    clade, sigma, rep = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    W = f'{ME}/work{TEST if WORKTEST is None else WORKTEST}/{clade}_s{sigma}_r{rep:03d}'; os.makedirs(W, exist_ok=True)
    seed = 2026113000 + 7919 * rep + {'north': 0, 'south': 500000}[clade] + {0.01: 0, 0.1: 100000, 0.5: 200000}[sigma]
    rng = np.random.default_rng(seed)
    split, fwd0, afwd, mfwd, bi = history(clade, 'fit')
    dip = lambda n: max(4, int(round(n / 2 / Q)))
    NR = dip(split['size']); burn = int(round(BURN_N * NR)); present = burn + int(round(split['t'] / Q)) + 1
    tick = lambda ago: present - int(round(ago / Q))
    t_split, t_on = tick(split['t']), tick(T_ON); t_b = tick(fwd0[bi][0]); b1 = min(t_b, t_on) - 1
    ends, rates = [], []
    for k in range(NLOC):
        ends.append(k * LB + LB - 1); rates.append(min(.5, 4e-8 * Q))
        if k < NLOC - 1: ends.append(k * LB + LB); rates.append(.5)
    if LB == 50000: mrate_code = f'{QFRAC * 1.5e-8 * Q}'
    else:
        me, mr = [], []
        for k in range(NLOC):
            o = k * LB; me += [o + CORE0 - 1, o + CORE1 - 1, o + LB - 1]; mr += [0.0, QFRAC * 1.5e-8 * Q, 0.0]
        mrate_code = f"c({','.join(map(str, mr))}), c({','.join(map(str, me))})"
    head = lambda sd: f'''initialize() {{
  setSeed({{SEED}});
  initializeTreeSeq();
  initializeMutationType("m2", 0.5, "n", 0.0, {sigma});
  m2.convertToSubstitution = F;
  initializeGenomicElementType("g1", m2, 1.0);
  initializeGenomicElement(g1, 0, {NLOC * LB - 1});
  initializeMutationRate({mrate_code});
  initializeRecombinationRate(c({','.join(map(str, rates))}), c({','.join(map(str, ends))}));
  defineGlobal("THETA", c(0.0, 0.0, 0.0)); defineGlobal("SD0", {sd});
}}
1: late() {{
  for (sp in sim.subpopulations) {{ z = sp.individuals.sumOfMutationsOfType(m2); d2 = (z - THETA[sp.id])^2; sp.individuals.fitnessScaling = exp(-(d2 - min(d2)) / {2 * VS / Q}); }}
}}
'''
    def events(fwd, lo, hi):
        """size / split / migration events with lo < tick <= hi"""
        out = []
        if lo < t_split <= hi: out.append((t_split, f'sim.addSubpopSplit("p2", {dip(fwd[0][2])}, p1); p1.setSubpopulationSize({dip(afwd[0][2])});'))
        for k in range(1, len(fwd)): out.append((tick(fwd[k][0]), f'p2.setSubpopulationSize({dip(fwd[k][2])});'))
        for k in range(1, len(afwd)): out.append((tick(afwd[k][0]), f'p1.setSubpopulationSize({dip(afwd[k][2])});'))
        for s0, s1, M in mfwd:
            out.append((max(tick(s0), t_split + 1), f'p1.setMigrationRates(p2, {min(.25, M[0][1] * Q)}); p2.setMigrationRates(p1, {min(.25, M[1][0] * Q)});'))
        out = [(t, c) for t, c in out if lo < t <= hi and t < present]
        return '\n'.join(f'{t} early() {{ {c} }}' for t, c in sorted(out))
    def migr_at(t):
        """migration statement for the matrix active at tick t (re-applied after loading a state)"""
        if t < t_split: return ''
        for s0, s1, M in mfwd:
            if tick(s0) <= t < tick(s1) or (s1 == 0 and t >= tick(s0)):
                return f'p1.setMigrationRates(p2, {min(.25, M[0][1] * Q)}); p2.setMigrationRates(p1, {min(.25, M[1][0] * Q)});'
        return ''
    # ---------- stage 1
    s1 = f'{W}/state1.trees'; meta1 = f'{W}/state1.json'
    if not os.path.exists(meta1):
        sc = head('0.0').replace('{SEED}', str(seed % (2**31 - 1) + 1)) + f'''1 early() {{ sim.addSubpop("p1", {NR}); }}
{events(fwd0, 0, b1)}
1:{burn} late() {{ if (sim.cycle % 5000 == 0 | sim.cycle == {burn}) {{ z = p1.individuals.sumOfMutationsOfType(m2); catn("VG " + sim.cycle + " " + var(z) + " " + size(sim.mutationsOfType(m2))); }} }}
{burn} late() {{ z = p1.individuals.sumOfMutationsOfType(m2); defineGlobal("SD0", sd(z)); catn("SD0 " + SD0); }}
{b1} late() {{ sim.treeSeqOutput("{s1}"); catn("SAVED " + sim.cycle); sim.simulationFinished(); }}
'''
        out, secs = run(sc, f'{W}/stage1')
        sd0 = float([l for l in out.splitlines() if l.startswith('SD0')][0].split()[1])
        json.dump(dict(SD0=sd0, seconds=secs, vg=[l for l in out.splitlines() if l.startswith('VG')], burn=burn, present=present, t_on=t_on, b1=b1), open(meta1, 'w'))
    M1 = json.load(open(meta1)); sd0 = M1['SD0']
    for fo in FOUNDERS:
        split, fwd, afwd, mfwd, bi = history(clade, fo)
        s2 = f'{W}/state2_{fo}.trees'
        if not os.path.exists(s2) and b1 >= t_on - 1:   # no ticks between state 1 and the shift (coarse test scaling only)
            import shutil; shutil.copy(s1, s2)
        if not os.path.exists(s2):
            sc = head(sd0).replace('{SEED}', str((seed + 11 + FOUNDERS_ALL.index(fo)) % (2**31 - 1) + 1)) + f'''1 late() {{ sim.readFromPopulationFile("{s1}"); {migr_at(b1)} for (sp in sim.subpopulations) {{ z = sp.individuals.sumOfMutationsOfType(m2); d2 = (z - THETA[sp.id])^2; sp.individuals.fitnessScaling = exp(-(d2 - min(d2)) / {2 * VS / Q}); }} }}
{events(fwd, b1, t_on - 1)}
{t_on - 1} late() {{ sim.treeSeqOutput("{s2}"); catn("SAVED " + sim.cycle); sim.simulationFinished(); }}
'''
            run(sc, f'{W}/stage2_{fo}')
        for S, pair in SHIFTS:
            sa, sd_ = (float(pair[1:]) * S, S) if re.fullmatch(r'a[0-9.]+', pair) else {'eq': (S, S), 'der5': (S, 5 * S), 'anc5': (5 * S, S)}[pair]
            tid = f'{clade}_s{sigma}_S{S}_{pair}_{fo}' + ('_grad' if GRADUAL else ''); od = f'{ME}/results{TEST}/{tid}'; os.makedirs(od, exist_ok=True)
            dest = f'{od}/rep_{rep:03d}.json'
            if os.path.exists(dest):
                if os.environ.get('TP_REPLAY_SAMPLING') == '1':
                    # Replay the draws an uninterrupted run consumed for this saved treatment.
                    with open(dest) as saved:
                        previous = json.load(saved)
                    sizes = {int(line.split()[2]): int(line.split()[-1])
                             for line in previous['log'] if line.startswith('END pop ')}
                    for pop, n in enumerate(NSAMP[clade], start=1):
                        rng.choice(sizes[pop], n, replace=False)
                    if CLASSIFY:
                        for _ in range(2):
                            rng.integers(1, 2**31 - 1)
                continue
            stem = f'{W}/final_{fo}_S{S}_{pair}' + ('_grad' if GRADUAL else '')
            # gradual: optimum rises linearly each tick from the shift tick to the present (reaches the full shift at the present)
            gradual_code = (f'{t_on}:{present} early() {{ f = (sim.cycle - {t_on} + 1) / {present - t_on + 1}; THETA[1] = f * {sa} * SD0; THETA[2] = f * {sd_} * SD0; }}\n') if GRADUAL else ''
            sc = head(sd0).replace('{SEED}', str((seed + 101 + 7 * FOUNDERS_ALL.index(fo) + (SHIFTS_ALL.index((S, pair)) if (S, pair) in SHIFTS_ALL else 50 + S + int(round(100 * float(pair[1:]))) if re.fullmatch(r'a[0-9.]+', pair) else 50 + S) + (5000 if GRADUAL else 0)) % (2**31 - 1) + 1)) + f'''1 late() {{ sim.readFromPopulationFile("{s2}"); {migr_at(t_on - 1)} for (sp in sim.subpopulations) {{ z = sp.individuals.sumOfMutationsOfType(m2); d2 = (z - THETA[sp.id])^2; sp.individuals.fitnessScaling = exp(-(d2 - min(d2)) / {2 * VS / Q}); }} }}
{events(fwd, t_on - 1, present)}
{t_on} early() {{
  THETA[1] = {0 if GRADUAL else sa} * SD0; THETA[2] = {0 if GRADUAL else sd_} * SD0;
  sim.treeSeqRememberIndividuals(sim.subpopulations.individuals, permanent=T);
  muts = sim.mutationsOfType(m2); l = "id\\tfreq_onset_anc\\tfreq_onset_der";
  fa = sim.mutationFrequencies(p1, muts); fd = sim.mutationFrequencies(p2, muts);
  for (j in seqAlong(muts)) l = c(l, paste(asString(muts[j].id), format("%.8f", fa[j]), format("%.8f", fd[j]), sep="\\t"));
  writeFile("{stem}.onset.tsv", l);
  for (sp in sim.subpopulations) {{ z = sp.individuals.sumOfMutationsOfType(m2); catn("ONSET pop " + sp.id + " meanz " + mean(z) + " sd " + sd(z) + " theta " + THETA[sp.id] + " N " + sp.individualCount); }}
}}
{gradual_code}{present} late() {{
  muts = sim.mutationsOfType(m2); l = "id\\tposition\\teffect\\torigin_tick\\torigin_pop\\tfreq_anc\\tfreq_der";
  fa = sim.mutationFrequencies(p1, muts); fd = sim.mutationFrequencies(p2, muts);
  for (j in seqAlong(muts)) if (fa[j] > 0 | fd[j] > 0) l = c(l, paste(asString(muts[j].id), asString(muts[j].position), format("%.8g", muts[j].selectionCoeff), asString(muts[j].originTick), asString(muts[j].subpopID), format("%.8f", fa[j]), format("%.8f", fd[j]), sep="\\t"));
  writeFile("{stem}.final.tsv", l);
  for (sp in sim.subpopulations) {{ z = sp.individuals.sumOfMutationsOfType(m2); catn("END pop " + sp.id + " meanz " + mean(z) + " sd " + sd(z) + " theta " + THETA[sp.id] + " N " + sp.individualCount); }}
  sim.treeSeqOutput("{stem}.trees"); sim.simulationFinished();
}}
'''
            pass
            if not os.path.exists(stem + '.trees'):
                out, secs = run(sc, stem)
                open(stem + '.log', 'w').write(out)
            log = [l for l in open(stem + '.log').read().splitlines() if l.startswith(('ONSET', 'END'))]
            R = truth(stem, present, t_on, clade, sa, sd_, rng, save_geno=(dest.replace('.json', '.geno.npz') if CLASSIFY else None), NR=NR)
            R.to_csv(dest.replace('.json', '.tsv'), sep='\t', index=False)
            summ = {p: dict(n=int((R['pop'] == p).sum()) if len(R) else 0, standing=int(R[R['pop'] == p].standing.sum()) if len(R) else 0,
                            soft=int((R[R['pop'] == p].true_type == 'soft').sum()) if len(R) else 0,
                            complete=int(R[R['pop'] == p].complete.sum()) if len(R) else 0) for p in ['anc', 'der']}
            json.dump(dict(treatment=tid, rep=rep, clade=clade, sigma=sigma, S=S, pairing=pair, S_anc=sa, S_der=sd_, founder=fo, Q=Q, vs=VS, qfrac=QFRAC,
                           burn_N=BURN_N, T_on=T_ON, seed=seed, SD0=sd0, stage1=M1, der_epochs=fwd, anc_epochs=afwd, migration=mfwd, log=log, summary=summ,
                           status='ok'), open(dest, 'w'), default=str)
            for e in ('.trees', '.onset.tsv', '.final.tsv', '.slim'):
                try: os.remove(stem + e)
                except FileNotFoundError: pass
            print(tid, rep, summ, flush=True)
    print('replicate complete', clade, sigma, rep)

def truth(stem, present, t_on, clade, sa, sd_, rng, save_geno=None, NR=None):
    on = pd.read_csv(stem + '.onset.tsv', sep='\t').groupby('id').max(); fin = pd.read_csv(stem + '.final.tsv', sep='\t')
    ts = tskit.load(stem + '.trees'); t_on_ago = present - t_on
    alive = pyslim.individuals_alive_at(ts, 0); ipop = np.array([ts.individual(i).population for i in alive])
    na, nd = NSAMP[clade]; samp = {1: rng.choice(alive[ipop == 1], na, replace=False), 2: rng.choice(alive[ipop == 2], nd, replace=False)}
    nodes = {k: np.array([n for i in v for n in ts.individual(i).nodes]) for k, v in samp.items()}
    rows = []
    for pop, col, ocol, S in [(1, 'freq_anc', 'freq_onset_anc', sa), (2, 'freq_der', 'freq_onset_der', sd_)]:
        cand = fin[((np.sign(fin.effect) == np.sign(S)) if S != 0 else True) & (fin[col] >= .3)]   # S = 0 (no shift): either sign
        for r in cand.itertuples():
            f0 = float(on.loc[r.id, ocol]) if r.id in on.index else 0.0
            pos = int(r.position); tree = ts.at(pos); hasm = set()
            for s in tree.sites():
                if int(s.position) != pos: continue
                for m in s.mutations:
                    if int(r.id) in [int(x) for x in m.derived_state.split(',') if x]:
                        hasm.update(tree.nodes(m.node))
            carriers = [u for u in nodes[pop] if u in hasm]
            if not carriers: continue
            fs = len(carriers) / len(nodes[pop])
            if fs < .5 or fs - f0 < .25: continue
            lin = {}
            for u in carriers:
                v = u
                while ts.node(v).time < t_on_ago - 1e-9 and tree.parent(v) != tskit.NULL: v = tree.parent(v)
                lin[v] = lin.get(v, 0) + 1
            q = np.array(list(lin.values()), float) / len(carriers); standing = f0 > 0
            k5 = int((q >= .05).sum()) if standing else 1
            rows.append(dict(pop='anc' if pop == 1 else 'der', id=int(r.id), block=pos // LB, effect=float(r.effect), origin_tick=int(r.origin_tick),
                             origin_pop=int(r.origin_pop), standing=bool(standing), freq_onset=f0, freq_sample=fs, freq_pop=float(getattr(r, col)),
                             onset_lineages=len(lin) if standing else 1, lineages_ge5pct=k5, eff_lineages=float(1 / (q ** 2).sum()) if standing else 1.0,
                             true_type='soft' if k5 >= 2 else 'hard', complete=fs >= .95))
    if save_geno:
        import msprime
        sn = list(nodes[1]) + list(nodes[2])
        tsr = ts.simplify(samples=sn, keep_input_roots=True)          # sample nodes become 0..n-1 in this order (ancestral first)
        pos_, rr = [0], []
        for k in range(NLOC):
            pos_ += [k * LB + LB - 1, k * LB + LB] if k < NLOC - 1 else [NLOC * LB]
            rr += [min(.5, 4e-8 * Q), .5] if k < NLOC - 1 else [min(.5, 4e-8 * Q)]
        tsr = pyslim.recapitate(tsr, ancestral_Ne=NR, recombination_rate=msprime.RateMap(position=pos_, rate=rr), random_seed=int(rng.integers(1, 2**31 - 1)))
        tsr = msprime.sim_mutations(tsr, rate=1.5e-8 * Q, model=msprime.SLiMMutationModel(type=0, next_id=pyslim.next_slim_mutation_id(tsr)),
                                    random_seed=int(rng.integers(1, 2**31 - 1)), keep=True)
        Gm = (tsr.genotype_matrix(samples=list(range(len(sn)))) > 0).astype(np.int8); gpos = tsr.tables.sites.position.astype(np.int64)
        np.savez_compressed(save_geno, pos=gpos, G=Gm, n_anc_hap=len(nodes[1]), n_der_hap=len(nodes[2]), block_len=LB, core0=CORE0, core1=CORE1)
    return pd.DataFrame(rows, columns=['pop', 'id', 'block', 'effect', 'origin_tick', 'origin_pop', 'standing', 'freq_onset', 'freq_sample', 'freq_pop',
                                       'onset_lineages', 'lineages_ge5pct', 'eff_lineages', 'true_type', 'complete'])

if __name__ == '__main__': main()
