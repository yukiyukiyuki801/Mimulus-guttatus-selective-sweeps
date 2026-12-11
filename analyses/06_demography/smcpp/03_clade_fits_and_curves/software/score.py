"""Native held-out likelihood with the fitted model and rho fixed."""
from pathlib import Path
import argparse,json,os,sys
from smcpp.commands.command import add_common_estimation_args,add_model_parameters,add_pop_parameters
from smcpp.analysis.analysis import Analysis
from smcpp import model
from run_native import configure

def main():
    p=argparse.ArgumentParser();p.add_argument('--model',required=True);p.add_argument('--result',required=True)
    p.add_argument('--cores',type=int,default=30);p.add_argument('--seed',type=int,default=0)
    add_common_estimation_args(p);add_model_parameters(p);add_pop_parameters(p);p.add_argument('data',nargs='+')
    a=p.parse_args();configure(a.cores,a.Nmax,a.Nmin)
    import numpy as np
    np.random.seed(a.seed)
    from smcpp.log import init_logging,setup_logging
    init_logging();setup_logging(0)
    Path(a.outdir).mkdir(parents=True,exist_ok=True)
    d=json.loads(Path(a.model).read_text());fitted=model.SMCModel.from_dict(d['model'])
    z=Analysis(a.data,a);z.model=fitted;z.rho=d['rho'];z.alpha=d['alpha'];z.E_step()
    ll=float(z.loglik(False));assert np.isfinite(ll)
    Path(a.result).write_text(json.dumps(dict(native_loglik=ll,trained_model=a.model,trained_rho=d['rho'],heldout_files=a.data,model_not_optimized_on_holdout=True),indent=2)+'\n')

if __name__=='__main__':main()
