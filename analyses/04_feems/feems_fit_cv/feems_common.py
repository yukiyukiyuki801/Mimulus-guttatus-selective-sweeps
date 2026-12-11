"""FEEMS refit on the 662 M. guttatus plants with leave-one-node-out CV over an extended
lambda / lambda_q grid. Shared helpers: load 662-sample genotypes and coordinates and build the FEEMS SpatialGraph exactly as
scripts/run_feems_shared_snps.py did (mean imputation, scale_snps=True, custom 0.5-degree triangular grid, buffer 1)."""
import numpy as np
if not hasattr(np, "Inf"):
    np.Inf = np.inf
import pandas as pd
from pandas_plink import read_plink
from sklearn.impute import SimpleImputer
from feems import SpatialGraph
from feems.utils import prepare_graph_inputs

R = "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/population_structure/feems_662_cv_20261208"
META = "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/salinity_scratch_archive_20260712/redo_new_vcf_939/939_with_population_names_with_adaptive_5_zone.reclassified.csv"
PLINK = f"{R}/data/guttatus_4fold_ldpruned_662"
GRID = f"{R}/data/custom_triangle_grid_0p5deg_662.shp"
LAMB = np.geomspace(1e-2, 1e4, 13)[::-1]      # half-decade steps, descending as in the original script (warm starts)
LAMB_Q = np.geomspace(1e-2, 1e4, 7)[::-1]     # decade steps
RANDOM_STATE = 500                            # FEEMS default in run_cv_joint

def load_graph():
    bim, fam, G = read_plink(PLINK)
    meta = pd.read_csv(META)
    meta = meta.loc[meta["final_classification"].eq("guttatus")].drop_duplicates(subset=["BAM"])
    m = fam[["iid"]].merge(meta, left_on="iid", right_on="BAM", how="left")
    assert m["BAM"].notna().all() and m[["Long", "Lat"]].notna().all().all() and len(m) == 662
    coord = m[["Long", "Lat"]].astype(float).to_numpy()
    geno = SimpleImputer(missing_values=np.nan, strategy="mean").fit_transform(np.array(G).T)
    outer, edges, grid, _ = prepare_graph_inputs(coord=coord, ggrid=GRID, translated=False, buffer=1.0, outer=None)
    sp = SpatialGraph(geno, coord, grid, edges, scale_snps=True)
    return sp, m, coord, edges, grid
