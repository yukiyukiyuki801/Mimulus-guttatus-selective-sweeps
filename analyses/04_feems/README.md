# 04. FEEMS effective migration and local migration

Purpose: estimate effective migration surfaces for the 662 *M. guttatus* plants, choose the smoothing penalties by cross-validation, and summarize local migration per sampled grid node along latitude and among the six focal groups.

Manuscript items: Fig 1B; S3 Fig; Methods "Sample classification and population structure"; S1 Text Methods S1 ("Population structure").

## Inputs
- PLINK bed `fastmixture_shared_snps/guttatus_4fold_ldpruned_667` (fourfold LD-pruned SNPs; folder 03) and remove list `paper_figures_plosbio_20261204/pca/remove5.txt` (five contaminants).
- Sample coordinates from `939_with_population_names_with_adaptive_5_zone.reclassified.csv` (folder 03).
- For local migration: TESS3 individual table (coordinates, clades) and the six-group popmap (folder 03).

## Steps
Root `population_structure/feems_662_cv_20261208/` (run from its `software/` folder).
1. `feems_fit_cv/prep.sbatch`: plink2 subset to 662 plants; `make_feems_triangle_grid.py --spacing 0.5 --buffer 1.5` builds the triangular 0.5-degree grid; checks the graph (`feems_common.py`: mean imputation, `scale_snps=True`, buffer 1).
2. `feems_fit_cv/cv.sbatch` (array 0-74, 2 folds per task; `feems_cv_folds.py`): leave-one-observed-node-out CV following `feems.cross_validation.run_cv_joint` (random_state 500, default alpha settings, warm starts). Grid lambda = 10^-2 to 10^4 (13 half-decade values), lambda_q = 10^-2 to 10^4 (7 values). Per-fold errors in `cv/fold_XXXX.npy`.
3. `feems_fit_cv/combine.sbatch` (`feems_combine_fit.py`): mean CV error per pair (`results/feems_cv_grid.tsv`, `selected_lambda.json`), final fit on all 662 plants -> `results/edgew_selected.csv`, `nodepos_selected.csv`; comparison fit lambda = 20, lambda_q = 0.1 -> `edgew_lambda20_q0p1.csv`, `nodepos_lambda20_q0p1.csv`.
4. `local_migration/site_migration.R` (root `population_structure/feems_site_migration_20261210/`): local migration of a node = mean log10(w / mean w) of its edges; plants assigned to the nearest node; Spearman correlation with latitude within clade; derived vs ancestral comparison with 10,000 label permutations among nodes. Outputs `results/node_local_migration_selected.tsv`, `group_nodes_selected.tsv`, `latitude_tests.tsv`, `group_tests.tsv` (plus lambda-20 versions).

## Software
FEEMS 2.0 (with FEEMSmix; conda env `feems_e`), pandas_plink 2.3.2, scikit-learn, PLINK 2, R (ggplot2).

## Outputs used by figure scripts
`fig1_overview.R` reads `edgew_selected.csv`, `nodepos_selected.csv`; `S3_feems_local_migration.R` reads the four local-migration tables.
