"""Run leave-one-observed-node-out FEEMS CV for a chunk of folds (identical fold split and per-fold loop to
feems.cross_validation.run_cv_joint, FEEMS defaults alpha = 1/mean(w0), alpha_q = 1/mean(s2), lb 1e-6, ub 1e6, factr 1e10;
the loop is only split across Slurm tasks). Usage: feems_cv_folds.py TASK CHUNK"""
import sys, math, os
from copy import deepcopy
import numpy as np
from feems_common import *
from feems.cross_validation import setup_k_fold_cv, train_test_split, predict_snps

task, chunk = int(sys.argv[1]), int(sys.argv[2])
sp, *_ = load_graph()
sp.fit_null_model(verbose=False)
w0, s2 = sp.w0, sp.s2
alpha, alpha_q = 1.0 / w0.mean(), 1.0 / sp.s2.mean()
n_folds = sp.n_observed_nodes
is_train = setup_k_fold_cv(sp, n_folds, random_state=RANDOM_STATE)
folds = [f for f in range(task * chunk, (task + 1) * chunk) if f < n_folds]
print("observed nodes (folds):", n_folds, "this task:", folds, flush=True)
for fold in folds:
    out = f"{R}/cv/fold_{fold:04d}.npy"
    if os.path.exists(out):
        continue
    err = np.full((len(LAMB_Q), len(LAMB)), np.nan)
    if sp.factor is not None:
        sp.factor = None
    tr, te = train_test_split(sp, is_train[:, fold])
    init_w, init_s2 = [w0], [s2]
    for i, lw in enumerate(LAMB):
        w_init = init_w[-1]
        for iq, lq in enumerate(LAMB_Q):
            s2_init = init_s2[-1]
            try:
                tr.fit(lamb=float(lw), lamb_q=float(lq), optimize_q="n-dim", w_init=w_init, s2_init=s2_init,
                       alpha_q=float(alpha_q), alpha=float(alpha), factr=1e10, lb=math.log(1e-6), ub=math.log(1e6), verbose=False)
                _, e = predict_snps(sp, tr, te)
                err[iq, i] = e
            except Exception as exc:
                print("fit failed", fold, lw, lq, exc, flush=True)
            w_init, s2_init = deepcopy(tr.w), deepcopy(tr.s2)
            if i == 0:
                init_w.append(w_init); init_s2.append(s2_init)
    np.save(out + ".tmp.npy", err); os.replace(out + ".tmp.npy", out)
    print("fold done", fold, flush=True)
