#!/bin/bash
#SBATCH --job-name=p55_parity
#SBATCH --partition=day,ycga,scavenge
#SBATCH --account=coughlan
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=2:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208/logs/parity_%j.out
# parity of the adapted feature code against original features (3 original Chr_01 sets)
set -euo pipefail
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208
PY=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/diploshic_env/bin/python
$PY -I $R/software/s2_unit_features.py Chr_01 0 1 $R/design/parity_sets_original.json $R/work/parity/Chr_01.parity.npz
$PY -I - <<'P'
import numpy as np, json
R='/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208'
a=np.load(f'{R}/work/parity/Chr_01.parity.npz'); b=np.load('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_existing_classifiers_20261114/work/feat/Chr_01.c00.npz')
res={}
for k in a.files:
    x,y=a[k],b[k]; same=bool(np.array_equal(x,y,equal_nan=True)); res[k]=dict(shape=list(x.shape),identical=same,maxabs=float(np.nanmax(np.abs(x.astype(float)-y.astype(float)))) if x.size else 0.0)
json.dump(dict(all_identical=all(v['identical'] for v in res.values()),arrays=res),open(f'{R}/results/parity_feature_check.json','w'),indent=1)
print(json.dumps(res,indent=1))
P
