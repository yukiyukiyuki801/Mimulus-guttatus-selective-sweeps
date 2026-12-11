"""Q7b: freeze the case list. Per pair x focal group: PRE_STANDING 100, POST_STANDING 50, DENOVO 50 (fixation age
from the focal group's structured-SLiM library range) and PRE_STANDING_OLDFIX 50 (fixation 0-5000 generations, sensitivity).
Pilot = rep < 2 of every class (48 cases); case ids put pilot cases first."""
import json, hashlib
import q7b_common as C
N = {'PRE_STANDING': 100, 'POST_STANDING': 50, 'DENOVO': 50, 'PRE_STANDING_OLDFIX': 50}
rows = []
for pair in ['north', 'coast', 'south']:
    for focal in ['anc', 'der']:
        for cls, n in N.items():
            for rep in range(n): rows.append(dict(pair=pair, focal=focal, cls=cls, rep=rep))
rows.sort(key=lambda x: (x['rep'] >= 2, x['rep'], x['pair'], x['focal'], x['cls']))
for i, x in enumerate(rows):
    x['id'] = i; x['pilot'] = x['rep'] < 2
    x['seed'] = int(hashlib.sha256(f"q7b|{x['pair']}|{x['focal']}|{x['cls']}|{x['rep']}".encode()).hexdigest()[:12], 16)
json.dump(rows, open(C.ROOT / 'design/cases.json', 'w'), indent=0)
contract = dict(analysis='Q7b Relate allele-age recovery, pre-split standing variants, FSC point histories', date='2026-11-23',
                authority='User 23 Nov 2026: rerun Q7 with many standing variants older than the split; FSC history only (no selfing, no '
                          'locality structure); true phase; fixation-age range matched to each group structured-SLiM library',
                Q=C.Q, L=C.L, central=C.CENTRAL, pairs={k: {kk: (str(vv) if kk == 'par' else vv) for kk, vv in v.items()} for k, v in C.PAIRS.items()},
                fixation_max_generations=C.FIXMAX, oldfix_max_generations=5000, s_log_uniform=C.S_LOG_UNIFORM, mu_uniform=C.MU_UNIFORM,
                r_exponential_scale=C.R_EXP_SCALE, r_cap=C.R_CAP, standing_f0_max=C.F0_MAX, relate_mu=C.RELATE_MU, relate_r=C.RELATE_R,
                counts=N, n_cases=len(rows), n_pilot=sum(x['pilot'] for x in rows))
json.dump(contract, open(C.ROOT / 'design/contract.json', 'w'), indent=1)
print(len(rows), contract['n_pilot'])
