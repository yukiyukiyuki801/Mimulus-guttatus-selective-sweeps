import os,json,time,subprocess,glob
from pathlib import Path
import numpy as np
BIN=Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/diploshic_improvement_20261026/software/discoal_source/discoal')
L=550000

def write(p,x):
 p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(x,indent=2)+'\n');t.replace(p)


def command(history,n,sites,mu,r,s,tau,x,f0=0,ua=0,pop=0,trajectory_N=None):
 N=history['reference_diploid_Ne'];cmd=[str(BIN),str(2*n),'1',str(sites),'-t',str(4*N*mu*sites),'-r',str(4*N*r*sites)]
 for e in history['backward_epochs'][1:]:cmd+=['-en',str(e['age_generations']/(4*N)),str(pop),str(e['Ne']/N)]
 if s:
  cmd+=['-ws',str(tau),'-a',str(2*N*s),'-x',str(x),'-i','40']
  if trajectory_N is not None:cmd+=['-N',str(max(2,round(trajectory_N)))]
  if f0:cmd+=['-f',str(f0)]
  if ua:cmd+=['-uA',str(ua)]
 return cmd


def execute(cmd,out,seed,seconds):
 start=time.monotonic();cmd=cmd+['-d',str(seed),str(seed+100003)]
 with (out.with_suffix('.ms')).open('w') as f,(out.with_suffix('.stderr')).open('w') as e:
  p=subprocess.Popen(cmd,stdout=f,stderr=e,cwd=out.parent,start_new_session=True)
  try:rc=p.wait(timeout=seconds);state='complete' if rc==0 else 'simulator_error'
  except subprocess.TimeoutExpired:
   import signal
   os.killpg(p.pid,signal.SIGKILL);p.wait();rc=-9;state='time_budget'
  # The simulator hardcodes trajectory temp files in /tmp. Only clean this child PID.
  for name in glob.glob(f'/tmp/discoal_traj_{p.pid}_*.tmp'):Path(name).unlink(missing_ok=True)
 result=dict(state=state,returncode=rc,seconds=time.monotonic()-start,command=cmd,seed=seed,stderr=out.with_suffix('.stderr').read_text()[-2000:])
 if state=='complete':
  txt=out.with_suffix('.ms').read_text();assert txt.count('//')==1 and 'segsites:' in txt,'Malformed discoal output'
 write(out.with_suffix('.json'),result);return result


def parse_ms(p,n):
 from diploshic.msTools import msPositionsToIntegerPositions
 text=p.read_text().split('//',1)[1].strip().splitlines();S=int(text[0].split(':')[1])
 if S==0:return np.empty(0,np.int32),np.empty((0,2*n),np.int8)
 pp=msPositionsToIntegerPositions(list(map(float,text[1].split()[1:])),L);hh=np.array([np.frombuffer(x.strip().encode(),np.uint8)-48 for x in text[2:] if x.strip()],np.int8);assert hh.shape==(2*n,S)
 return np.asarray(pp,np.int32)-1,hh.T
