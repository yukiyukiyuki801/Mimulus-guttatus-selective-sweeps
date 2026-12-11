"""500-family NEUTRAL/HARD/SOFT libraries on the user-selected backgrounds.
Families 0-399 library_train, 400-499 library_heldout (convention). Seeds 1400000000 + group*1e6 + family*1009."""
import json,hashlib,sys
R='/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/neutral_structure_selfing_fit_20261118'
C=json.load(open(f'{R}/design/configs.json'));S=f'{R}/selection'
CHOSEN=dict(a.split('=') for a in sys.argv[1:])   # group=variant
try: cases=json.load(open(f'{S}/cases.json'))
except FileNotFoundError: cases=[]
GI={'north_anc_node672':0,'south_anc_node1145_noSCH':1,'coast_anc_node997':2,'coast_der_node1057':3,'north_der_node968':4,'south_der_node1194':5}
for g,v in CHOSEN.items():
    if any(c['group']==g for c in cases): continue
    cfg=C[v];json.dump(dict(config=cfg,config_sha256=hashlib.sha256(json.dumps(cfg,sort_keys=True).encode()).hexdigest(),user_selected_background=True,
        selection_basis='joint structure x selfing fit (fitting runs only), user-approved 2026-11-19'),open(f'{S}/{g}.frozen.json','w'),indent=1)
    for j in range(500): cases.append(dict(index=len(cases),group=g,variant=v,family=j,role='library_train' if j<400 else 'library_heldout',seed=1400000000+GI[g]*1000000+j*1009))
json.dump(cases,open(f'{S}/cases.json','w'),indent=1);print(len(cases))
