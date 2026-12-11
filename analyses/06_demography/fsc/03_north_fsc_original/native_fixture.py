from pathlib import Path
import subprocess, json, hashlib
ROOT=Path(__file__).resolve().parents[1]
BIN=ROOT.parent/'tools/fsc27_env/bin/fsc27093'
out=ROOT/'design/native_semantics';out.mkdir(parents=True,exist_ok=True)
events=[
    '100 1 1 0 300 0 0 absoluteResize',
    '200 0 0 0 1 0 1',
    '500 0 0 0 400 0 1 absoluteResize',
    '2000 1 0 1 500 0 2 absoluteResize',
]
template='''// Native semantics fixture, not empirical data
2 samples to simulate :
//Population effective sizes (number of genes)
100
200
//Samples sizes and samples age
4
4
//Growth rates
0
0
//Number of migration matrices
3
//matrix 0
0 0.0001
0.0002 0
//matrix 1
0 0.00001
0.00003 0
//matrix 2
0 0
0 0
//Historical events
4 historical events
{events}
//Independent loci
1 0
//Linkage blocks
1
//Block
FREQ 1 0 1.5e-8 OUTEXP
'''
result={}
for mode in ['explicit','keep','unsorted']:
    e=events.copy()
    if mode=='keep':
        e[0]=e[0].replace('0 0 absolute','0 keep absolute')
        e[2]=e[2].replace('0 1 absolute','0 keep absolute')
    if mode=='unsorted':e=[e[2],e[0],e[3],e[1]]
    d=out/mode;d.mkdir(exist_ok=True)
    (d/'test.par').write_text(template.format(events='\n'.join(e)))
    (d/'test_MSFS.obs').write_text('1 observations\n2 4 4\n'+' '.join(['100000']+['1']*24)+'\n')
    p=subprocess.run([str(BIN),'-i','test.par','-n','10000','-m','--multiSFS','-s0','-x','-q','-r','771231'],cwd=d,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=60)
    (d/'console.log').write_text(p.stdout)
    files=list(d.rglob('*MSFS*'))
    result[mode]={'returncode':p.returncode,'outputs':{str(f.relative_to(d)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files},'log_tail':p.stdout[-1200:]}
(out/'result.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
