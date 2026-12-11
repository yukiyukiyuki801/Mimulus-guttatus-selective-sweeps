"""refinement round: adds structure-onset time (Tx 0.25/1/4) and finer selfing;
extends migration to x64 for Coast der / North der (Coast der best was at the x16 edge). x64 configs = x16 config at the
same Tx with within_M x4. Same 20 replicate seeds/roles as round 1; existing variants are not duplicated."""
import json,copy
CX='/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/slim_six_groups_GH_structure_Q20_20261117'
R='/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/neutral_structure_selfing_fit_20261118'
C=json.load(open(f'{CX}/design/configs.json'));out=json.load(open(f'{R}/design/configs.json'));cases=json.load(open(f'{R}/design/cases.json'))
GRID={'coast_anc_node997':(['0.25','1','4','16'],['0.25','1','4'],[0.2,0.3,0.4,0.5,0.6]),
      'coast_der_node1057':(['4','16','64'],['0.25','1','4'],[0.2,0.4,0.6]),
      'north_der_node968':(['1','4','16','64'],['0.25','1','4'],[0.0,0.1,0.2]),
      'south_anc_node1145_noSCH':(['0.25','1','4'],['0.25','1','4'],[0.3,0.4,0.5]),
      'south_der_node1194':(['1','4'],['0.25','1','4'],[0.0,0.1,0.2])}  # round 2b (South groups)
added=0
for g,(MX,TX,SF) in GRID.items():
    reps=sorted({(c['replicate'],c['seed'],c['role']) for c in cases if c['group']==g});assert len(reps)==20
    for m in MX:
        for t in TX:
            src=[v for k,v in C.items() if v['group']==g and k.endswith(f'_Mx{"16" if m=="64" else m}_structureTx{t}')];assert len(src)==1,(g,m,t)
            for s in SF:
                name=f'{g}_Mx{m}_Tx{t}_self{s}'
                if name in out: continue
                v=copy.deepcopy(src[0]);v['variant']=name;v['selfing']=s;v['selfing_effective_Ne_correction']=1+s/(2-s)
                if m=='64': v['within_M']=v['within_M']*4;v['within_M_multiple']=64
                v['selfing_source']='structure x selfing grid (refinement); user authorized 2026-11-18'
                if g=='coast_der_node1057': v['history']['backward_epochs'][1]['Ne']=2000000.0;v['history_note']='middle-epoch Ne 2M'
                out[name]=v;added+=1
                for r,sd,role in reps: cases.append(dict(index=len(cases),variant=name,group=g,replicate=r,seed=sd,role=role))
json.dump(out,open(f'{R}/design/configs.json','w'),indent=1);json.dump(cases,open(f'{R}/design/cases.json','w'),indent=1)
print('added settings',added,'total cases',len(cases))
