#!/bin/bash
#SBATCH -J feems662_prep -p day -A coughlan -c 2 --mem 32G -t 2:00:00 -o logs/prep_%j.out
set -euo pipefail
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/population_structure/feems_662_cv_20261208; cd $R
B=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
module load PLINK/2_avx2_20221024
plink2 --bfile $B/fastmixture_shared_snps/guttatus_4fold_ldpruned_667 --allow-extra-chr --remove $B/paper_figures_plosbio_20261204/pca/remove5.txt --make-bed --out data/guttatus_4fold_ldpruned_662
cut -f2 data/guttatus_4fold_ldpruned_662.fam > data/samples_662.txt
test $(wc -l < data/samples_662.txt) -eq 662
source /home/ps2327/miniconda3/etc/profile.d/conda.sh; conda activate /home/ps2327/miniconda3/envs/feems_e
python $B/scripts/make_feems_triangle_grid.py --metadata /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/salinity_scratch_archive_20260712/redo_new_vcf_939/939_with_population_names_with_adaptive_5_zone.reclassified.csv --samples data/samples_662.txt --out-shp data/custom_triangle_grid_0p5deg_662.shp --spacing 0.5 --buffer 1.5
cd software && python -c "
from feems_common import *
sp,m,c,e,g=load_graph(); print('n_samples',len(m),'nodes',g.shape[0],'edges',e.shape[0],'observed nodes',sp.n_observed_nodes)
open('$R/data/n_observed_nodes.txt','w').write(str(sp.n_observed_nodes))"
