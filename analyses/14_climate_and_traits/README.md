# 14. Climate and common-garden traits

Purpose: compare present-day climate and climate change since the Last Glacial Maximum (LGM) between derived and ancestral sites, and compare common-garden traits between derived and ancestral groups.

Manuscript items: Fig 5D-F, S18 Fig, S19 Fig, S15 Table, S16 Table, S17 Table (Methods "Climate and common-garden traits"; S1 Text Methods S5).

## A. Climate (`climate/`)
Original location: `CH4/climate_paleo_20261201/` (final test script in `consistent_tests_20261208/`).

Inputs
- WorldClim 1.4 at 5 arc-min, present and LGM mean of CCSM4, MIROC-ESM and MPI-ESM-P: `CH4/enm/climate/worldclim_5m/derived/{current_bio1_19_5m.tif, lgm_CCSM4_MIROC-ESM_MPI-ESM-P_mean_bio1_19_5m.tif}` (prepared by the niche-model analysis).
- Sample coordinates `sites.tsv` (BAM, PopID, group, lat, lon) and sample metadata `CH4/metadata/939_with_population_names_with_adaptive_5_zone.reclassified.corrected_guttatus662.csv`; occurrence metadata `CH4/selection_scans/population_sweeps_existing_classifiers_20261114/design/sample_metadata_662.tsv`.
- LGM ice raster (CHELSA-TraCE21k 20 ka glacier surface) from `slurm/crop.sbatch`, resampled to the WorldClim grid (`rasters/ice_glz_20ka_on_worldclim_grid.tif`). Ice is recorded but not used (no ice mask in the reported analyses).

Steps (run order)
1. `sbatch slurm/crop.sbatch`: download/crop CHELSA layers and the 20 ka glacier surface (only the glacier layer is used by the reported analyses).
2. `python scripts/insitu_change.py worldclim nomask` -> `results/insitu_sites_worldclim_nomask.tsv` (per-site table with group and 662-sample flags, used in step 6).
3. Refugial niche (MaxEnt, maxnet): `sbatch --array=0-2 slurm/refugia_tune.sbatch` (`refugia_tune_grid.R`, random 10-fold CV over background buffer x predictors x features x regularization) -> `refugia/<set>_tuning_grid.tsv`.
4. `sbatch slurm/refugia_common.sbatch`: `select_common.py` picks one setting for North and South (OR10 <= 0.20 in both, then highest mean Boyce, then AUC), then `refugia_fit_best.R` refits and projects to present and LGM.
5. `Rscript scripts/refugia_redraw.R` -> `refugia/best_{northern,southern}_refugium_lgm_P10_nonextrap.tif` (LGM suitability >= P10 and not extrapolated).
6. `python scripts/niche_similarity.py` -> `results/pca_env_loadings.tsv`, `pca_env_variance.tsv`, `pca_env_background_sample.tsv`, `pca_env_refugium_{northern,southern}.tsv` (PCA of all regional cells of both periods, six variables bio5, bio6, bio8, bio12, bio15, bio18). Its last block (population correlations) reads `results/population_hardshare_niche.tsv` from an exploratory analysis that is not reported and not included here.
7. `python scripts/worldclim_consistent_tests.py` -> `consistent_tests_20261208/results/worldclim_population_climate.tsv`, `worldclim_anc_der_tests.tsv`, `worldclim_pca_variance.tsv`, `worldclim_pca_loading_correlations.tsv` (313 population IDs; present-day PCA; in-situ change = PC1-PC2 distance between present and LGM of the same cell; one value per cell per group; two-sided Wilcoxon, BH across 21 tests).

Outputs used: `worldclim_population_climate.tsv`, `worldclim_anc_der_tests.tsv`, `worldclim_pca_variance.tsv` (fig5_shift.R, S18_climate.R, tab_S15_climate.R); `results/pca_env_background_sample.tsv`, `pca_env_refugium_{northern,southern}.tsv` (fig5_shift.R).

Software: Python 3 with GDAL (osgeo), numpy, pandas, SciPy (>= 1.11, `false_discovery_control`); R 4.2.0 with terra 1.5.21, maxnet 0.1.4, dismo 1.3.5 (library `CH4/enm/Rlib`); GDAL command-line tools for `crop.sbatch`.

## B. Common-garden traits (`traits/`)
Original location: `CH4/selection_scans/morphology_six_groups_20261204/software/`.

Inputs
- Phenotypes from the common-garden experiment of Branch et al. (bioRxiv 2026): `inputs/All_species_Phenotype_Data_Dec.12.2025.csv` (658 *M. guttatus* plants used).
- Six-group sample table `CH4/selection_scans/sample_crosstype_audit_20261203/results/six_group_sample_crosstype.tsv`.

Steps (run from the analysis root, `Rscript`, seed 20261204; about 3 minutes)
1. `scripts/01_prepare.R`: match plants to groups by population, transform each trait (raw, log(x+1) or sqrt, least skewed), floral size PC1, greenhouse adjustment, missMDA imputation for the PCA traits -> `results/prepared.rds`, `trait_transformations.tsv`.
2. `scripts/02_pca.R` -> `results/PCA_six_groups_{scores,loadings,variance}.tsv`, `pca_objects.rds`.
3. `scripts/04_tests.R`: mixed models trait ~ clade x lineage + Batch + (1|population) + (1|bench) + (1|tray), Kenward-Roger, emmeans contrasts, BH; PERMANOVA on population means -> `results/LMM_contrasts.tsv`, `LMM_model_info_n_per_group.tsv`, `PERMANOVA_pairwise_popmeans.tsv`.
4. `scripts/06_focused_figures.R` -> `results/F2_PCscore_der_vs_anc.tsv` (PC score models), `F3_selected_traits_der_vs_anc.tsv`.
`00_common.R` holds shared settings and is sourced by steps 2 and 4.

Outputs used: the files above and `prepared.rds` (S19_traits.R, tab_S16-S17_traits.R).

Software: R 4.4.1 with lme4 1.1-35.4, lmerTest 3.1-3, pbkrtest 0.5.2, emmeans 1.10.2, vegan 2.6-6.1, missMDA 1.19, ggplot2 3.5.1.

## Not resolved
- The scripts that wrote `climate_paleo_20261201/sites.tsv` and `rasters/ice_glz_20ka_on_worldclim_grid.tif` were not found (likely one-off commands).

## Not included
CHELSA-based in-situ change, single-GCM and ice-mask versions, per-population hard-share correlations, the first-pass MaxEnt models, the merged North+South refugium, CHELSA present-climate figures, and trait figure scripts (03, 05) that do not produce reported values.
