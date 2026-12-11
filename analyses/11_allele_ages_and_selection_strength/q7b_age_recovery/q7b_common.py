"""Q7b (23 Nov 2026): shared definitions. FSC point histories are parsed from the best_joint_MLE.par
files (FSC27; deme 0 = ancestral group, deme 1 = derived group; N are haploid gene copies; migration matrices are backward rates)."""
import json, re
from pathlib import Path
B = Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4')
SS = B / 'selection_scans'
ROOT = SS / 'relate_age_recovery_presplit_20261123'
SLIM = B / 'tools/slim_origin_env/bin/slim'
RELATE = B / 'tools/relate/relate_v1.2.4_x86_64_static'
Q = 20; L = 550000; CENTRAL = (250000, 300000)
PAIRS = {
    'north': dict(par=B / 'fsc_north_reoptimization_20261109/results/models/IM_N3/best_joint_MLE.par', model='IM_N3',
                  anc='north_anc_node672', der='north_der_node968', n_anc=18, n_der=28, split_ci=(404528.95, 518078.0), NROOT_hap=904502),
    'coast': dict(par=B / 'fsc_coast_fourfold_N3_20261110/results/models/IM_N3/best_joint_MLE.par', model='IM_N3',
                  anc='coast_anc_node997', der='coast_der_node1057', n_anc=23, n_der=17, split_ci=(206729.0, 257080.875), NROOT_hap=921400),
    'south': dict(par=B / 'fsc_south_reoptimization_20261110/results/models/SC_N3/best_joint_MLE.par', model='SC_N3',
                  anc='south_anc_node1145_noSCH', der='south_der_node1194', n_anc=23, n_der=22, split_ci=(562747.0, 651328.0), NROOT_hap=820430),
}
# Each group's fixation-age range (generations) from the structured-SLiM libraries (slim_six_groups_GH_structure_Q20_20261117
# frozen contracts); Coast derived uses the user-selected active 0-100 library.
FIXMAX = {'north_anc_node672': 18.308325984569652, 'north_der_node968': 461.45006195688825, 'coast_anc_node997': 3.8455855089748856,
          'coast_der_node1057': 100.0, 'south_anc_node1145_noSCH': 13.597844937419392, 'south_der_node1194': 1550.5331627699538}
S_LOG_UNIFORM = (1e-3, 1e-1)          # genic s (het fitness 1+s, hom 1+2s), as the libraries
MU_UNIFORM = (7e-9, 2.3e-8)           # library mutation prior
R_EXP_SCALE, R_CAP = 4e-8, 8e-8       # library recombination prior: exponential(scale 4e-8) conditioned on r <= 8e-8
F0_MAX = 0.05                         # standing variants: focal-group frequency at onset in (0, 0.05]
OTHER_MAX = 0.05                      # ... and paired-group frequency at onset <= 0.05 (rare standing variation in both groups)
RELATE_MU, RELATE_R = 1.5e-8, 4e-8    # settings used on the real data


def parse_par(path):
    """Return present haploid sizes, migration matrices and events [(t, src, sink, frac, newsize, absolute, mig)] (mig None = keep)."""
    lines = [l.strip() for l in open(path) if l.strip() and not l.startswith('//')]
    sizes = [float(lines[1]), float(lines[2])]
    nmat = int(lines[7]); mats = []; i = 8
    for _ in range(nmat):
        mats.append([[float(x) for x in lines[i].split()], [float(x) for x in lines[i + 1].split()]]); i += 2
    nev = int(lines[i].split()[0]); i += 1; ev = []
    for k in range(nev):
        f = lines[i + k].split()
        ev.append(dict(t=float(f[0]), src=int(f[1]), sink=int(f[2]), frac=float(f[3]), size=float(f[4]),
                       mig=None if f[6] == 'keep' else int(f[6]), absolute='absoluteResize' in f))
    return dict(sizes=sizes, mats=mats, events=sorted(ev, key=lambda e: e['t']))


def history(par):
    """Piecewise history: list of epochs (t_start, t_end, N0_hap, N1_hap, M) with M backward 2x2; split time; root size."""
    p = parse_par(par); N = list(p['sizes']); M = p['mats'][0]; t0 = 0.; out = []; split = None; root = None
    for e in p['events']:
        if e['src'] != e['sink'] and e['frac'] == 1.0:
            out.append((t0, e['t'], N[0], N[1], M)); split = e['t']
            root = e['size'] if e['absolute'] else N[e['sink']] * e['size']; break
        out.append((t0, e['t'], N[0], N[1], M)); t0 = e['t']
        N[e['sink']] = e['size'] if e['absolute'] else N[e['sink']] * e['size']
        if e['mig'] is not None: M = p['mats'][e['mig']]
    return dict(epochs=out, split=split, root_hap=root)


def state_at(h, t):
    """(N0_hap, N1_hap, M) at t generations ago (t < split)."""
    for a, b, n0, n1, m in h['epochs']:
        if a <= t < b: return n0, n1, m
    raise ValueError(t)
