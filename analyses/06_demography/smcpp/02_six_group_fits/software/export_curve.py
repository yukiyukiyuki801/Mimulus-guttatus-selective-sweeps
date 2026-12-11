import csv,json,sys
from pathlib import Path
import numpy as np
from smcpp import model

source,dest=map(Path,sys.argv[1:])
res=json.loads(source.read_text());mod=res['model'];m=getattr(model,mod['class']).from_dict(mod)
if 'project_numerical_bounds' in res:
    from smcpp import defaults
    defaults.minimum_population_size=res['project_numerical_bounds']['Nmin_scaled']
    defaults.maximum_population_size=res['project_numerical_bounds']['Nmax_scaled']
x=np.insert(np.cumsum(m.s),0,0)*2*m.N0
# Native HMM value i applies from edge i to edge i+1. The last repeated
# value closes the final interval for an hv step, without shifting each jump.
y=m.stepwise_values().astype(float)*m.N0;y=np.r_[y,y[-1]]
assert len(x)==len(y) and np.isfinite(x).all() and np.isfinite(y).all() and (y>0).all()
dest.parent.mkdir(parents=True,exist_ok=True)
with dest.open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['year','Ne'])
    w.writerows(zip(x,y))
