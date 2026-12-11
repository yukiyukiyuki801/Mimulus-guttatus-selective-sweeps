"""Invoke the author's CLI with its Python worker pools bounded to allocated CPUs.

The native HMM, likelihood, missingness handling and optimizers are unchanged.
"""
import functools, os, sys

def configure(cores, nmax, nmin):
    from concurrent.futures import ThreadPoolExecutor
    from smcpp import data_filter,defaults
    # The installed/native CLI parses Nmax/Nmin but never propagates them.
    # Apply the declared scaled bounds to the native model and optimizer.
    defaults.maximum_population_size=nmax
    defaults.minimum_population_size=nmin
    defaults.maximum=nmax
    defaults.minimum=nmin
    import numpy as np
    from smcpp.analysis.base import BaseAnalysis
    native_E_step=BaseAnalysis.E_step
    def checked_E_step(a):
        answer=native_E_step(a)
        if not np.isfinite(float(a.loglik())):
            raise FloatingPointError('Native SMC++ nonfinite likelihood; numerical hold, not memory/time exhaustion')
        return answer
    BaseAnalysis.E_step=checked_E_step
    data_filter.ProcessParallelFilter.Pool=functools.partial(data_filter.mp_ctx.Pool,processes=cores)
    data_filter.ThreadParallelFilter.Pool=functools.partial(ThreadPoolExecutor,max_workers=cores)

def main():
    from smcpp.frontend.console import main as native_main
    cores=int(os.environ.get('SLURM_CPUS_PER_TASK','2'))
    if '--cores' in sys.argv:cores=int(sys.argv[sys.argv.index('--cores')+1])
    nmax=float(sys.argv[sys.argv.index('--Nmax')+1]) if '--Nmax' in sys.argv else 1000.
    nmin=float(sys.argv[sys.argv.index('--Nmin')+1]) if '--Nmin' in sys.argv else .001
    configure(cores,nmax,nmin)
    if os.environ.get('SMCPP_RESUME_POINT'):
        from resume_hooks import install
        install()
    return native_main()

if __name__=='__main__':sys.exit(main())
