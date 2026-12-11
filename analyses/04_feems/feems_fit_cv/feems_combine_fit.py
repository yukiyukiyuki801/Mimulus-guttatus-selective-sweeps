"""Combine the per-fold CV errors, choose (lambda, lambda_q) with the lowest mean leave-one-node-out error, flag grid-edge
optima, fit the selected model on all 662 plants and export edge weights / node positions (same format as the original run)."""
import glob, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from feems_common import *

files = sorted(glob.glob(f"{R}/cv/fold_*.npy"))
sp, m, coord, edges, grid = load_graph()
n_folds = sp.n_observed_nodes
assert len(files) == n_folds, (len(files), n_folds)
cv = np.stack([np.load(f) for f in files])            # folds x lambda_q x lambda
n_nan = int(np.isnan(cv).sum())
mean = np.nanmean(cv, axis=0)
rows = [dict(lambda_=float(l), lambda_q=float(q), mean_cv_error=float(mean[iq, i]), n_failed_folds=int(np.isnan(cv[:, iq, i]).sum()))
        for iq, q in enumerate(LAMB_Q) for i, l in enumerate(LAMB)]
tab = pd.DataFrame(rows).rename(columns={"lambda_": "lambda"}); tab.to_csv(f"{R}/results/feems_cv_grid.tsv", sep="\t", index=False)
iq, il = np.unravel_index(np.nanargmin(mean), mean.shape)
lam, lamq = float(LAMB[il]), float(LAMB_Q[iq])
edge = dict(lambda_at_edge=bool(il in (0, len(LAMB) - 1)), lambda_q_at_edge=bool(iq in (0, len(LAMB_Q) - 1)))
best = dict(lambda_=lam, lambda_q=lamq, mean_cv_error=float(mean[iq, il]), n_folds=int(n_folds), n_failed_fits=n_nan, **edge,
            lambda_grid=LAMB.tolist(), lambda_q_grid=LAMB_Q.tolist(), cv="leave-one-observed-node-out (FEEMS default)")
json.dump(best, open(f"{R}/results/selected_lambda.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
print(best, flush=True)

fig, ax = plt.subplots(figsize=(6, 4))
for k, q in enumerate(LAMB_Q):
    ax.plot(LAMB, mean[k], marker="o", ms=3, label=f"lambda_q = {q:g}")
ax.set_xscale("log"); ax.set_xlabel("lambda"); ax.set_ylabel("mean CV error"); ax.legend(fontsize=6)
fig.tight_layout(); fig.savefig(f"{R}/figures/feems_cv_curve.pdf"); fig.savefig(f"{R}/figures/feems_cv_curve.png", dpi=200)

for tag, (l, q) in {"selected": (lam, lamq), "lambda20_q0p1": (20.0, 0.1)}.items():
    sp.fit(lamb=l, lamb_q=q, optimize_q="n-dim")
    ns = [sp.nodes[n]["n_samples"] for n in range(len(sp.nodes))]
    np.savetxt(f"{R}/results/edgew_{tag}.csv", np.vstack((np.array(sp.edges).T, sp.w)).T, delimiter=",")
    np.savetxt(f"{R}/results/nodepos_{tag}.csv", np.vstack((sp.node_pos.T, ns)).T, delimiter=",")
    print("fitted", tag, l, q, flush=True)
m[["iid", "Long", "Lat", "PopCode"]].to_csv(f"{R}/results/sample_coordinates.tsv", sep="\t", index=False)
print("done")
