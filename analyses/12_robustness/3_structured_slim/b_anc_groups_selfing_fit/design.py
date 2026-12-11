"""joint locality-migration x selfing neutral grid per group.
Base configs = structured-SLiM configs (moments history + locality structure) at each group's -best structure onset;
within-locality migration multiples 0.25/1/4/16 (grid) x selfing 0/0.2/0.4/0.6/0.8 (new). Coast der middle-epoch Ne 2M
(within 2 lnL of best moments fit; matches the Coast der sweep library). Same 20 replicate seeds/roles as (14 fit, 6 held-out)
for every setting (common random numbers). Selfing census correction 1+F, F=s/(2-s), keeps moments effective sizes."""
import json,copy
CX='/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/slim_six_groups_GH_structure_Q20_20261117'
R='/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/neutral_structure_selfing_fit_20261118'
C=json.load(open(f'{CX}/design/configs.json'));cases=json.load(open(f'{CX}/design/cases.json'))
TX={'north_anc_node672':4,'north_der_node968':4,'coast_anc_node997':4,'coast_der_node1057':4,'south_anc_node1145_noSCH':4,'south_der_node1194':1}
out={};newcases=[]
for g,t in TX.items():
    reps=sorted({(c['replicate'],c['seed'],c['role']) for c in cases if c['group']==g});assert len(reps)==20
    for m in ['0.25','1','4','16']:
        base=[v for k,v in C.items() if v['group']==g and k.endswith(f'_Mx{m}_structureTx{t}')];assert len(base)==1,(g,m)
        for s in [0.0,0.2,0.4,0.6,0.8]:
            v=copy.deepcopy(base[0]);name=f'{g}_Mx{m}_Tx{t}_self{s}';v['variant']=name;v['selfing']=s;v['selfing_effective_Ne_correction']=1+s/(2-s)
            v['selfing_source']='structure x selfing grid; user authorized override 2026-11-18'
            if g=='coast_der_node1057': v['history']['backward_epochs'][1]['Ne']=2000000.0;v['history_note']='middle-epoch Ne 2M (moments profile dlnL 1.9)'
            out[name]=v
            for r,sd,role in reps: newcases.append(dict(index=len(newcases),variant=name,group=g,replicate=r,seed=sd,role=role))
json.dump(out,open(f'{R}/design/configs.json','w'),indent=1);json.dump(newcases,open(f'{R}/design/cases.json','w'),indent=1)
print(len(out),'settings',len(newcases),'cases')
