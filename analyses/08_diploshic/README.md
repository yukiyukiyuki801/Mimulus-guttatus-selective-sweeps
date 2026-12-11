# 08. Sweep detection and typing with diPloSHIC

Purpose: train one diPloSHIC convolutional neural network per focal group on discoal simulations under the group's own single-population moments history, score every eligible 50-kb window, and apply the reporting rules used in the paper (SNP-poor filter, P(hard)+P(soft) >= 0.9, 3-fold typing).

Manuscript items: Fig 3A-C (diPloSHIC parts), S10 Fig A-B, S11 Fig B-D (A uses `12_robustness`), S9 Table, S2 Data (window calls); training demographies also feed Fig 4A and the robustness tests in `12_robustness`.

All paths in the code are absolute and start at the project root `CH4 = /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4`. Scripts import each other by path, so they keep the numbered file names they had on the cluster.

## Inputs

- Six focal groups (North, South, Coast; ancestral and derived), sample profiles in `CH4/selection_scans/diploshic_native_groups_20261030/profiles`.
- Six-focal 131-sample variant VCFs (`smcpp_runs/smcpp_six_focal_variant_mask/vcf/by_chr/`), shared SNPable + failed-variant mask, 550-kb window/task table `selection_scans/diploshic_550kb_all_masked_models/tables/fvec_tasks.tsv` (shared variant-calling and filtering upstream).
- discoal binary compiled from source (kr-colab/discoal; commit not recorded), path in `implementation_sha256.json` of each run.

## Folders and run order

1. `1_moments_and_empirical_features/` (one copy per group; files are identical across groups)
   - `940_diploshic_literature_pipeline.py observations|extract <group> <chr>`: build per-group observation/mask banks and the 132 empirical diPloSHIC features of every 550-kb context (`broad_features.sbatch`, `coverage_report.sbatch`). Uses `941_diploshic_literature_features.py`, `original_feature_vector.py` (native diPloSHIC feature vector) and `native_statistics.py` (SFS projection).
   - `940 ... moments_inputs <group>` then `fit <group> <i>` (`own_moments.sbatch`) and `moments_report`: folded SFS of genomic-background 550-kb windows (projected to 20 haploid genomes, invariants from the callable mask), constant/2-epoch/3-epoch fits with `871_diploshic_single_clade_moments.py`, AIC selection among converged, step-stable fits; held-out blocks scored separately.
   - `942_diploshic_literature_selection.py neutral|report <group>`: neutral discoal checks of pi and SFS under the chosen history (`neutral_*.sbatch`, `cap2_neutral_*.sbatch`). `943`/`944` here are the group-stage copies used for the recombination-cap (2x, mean parameter 4e-8) neutral check.
2. `2_simulation_training_prediction/` (main branch, `CH4/selection_scans/diploshic_single_cnn_s001_20261101`)
   - Controller: `root_software/948_diploshic_single_cnn_s001.py prepare`, then per group `simulate <group> <task>` (`group_production_software/reference_*G.sbatch`), `reference_report`, `train` (`single_cnn_train.sbatch`), `freeze`, `empirical` (`empirical_parallel.sbatch`), `evaluation_report` (`heldout1500_report.sbatch`). 948 loads `943_diploshic_literature_training.py`, `946_diploshic_parallel_empirical.py`, `947_diploshic_cnn_recipe_comparison.py` (single-CNN recipe) and `long_runtime_adapter_20261105.py`.
   - Per-group staged code (`group_production_software/`, identical across groups): `924_diploshic_standing_reference.py` (reference simulation and CNN core), `873_diploshic_improvement_simulations.py` (discoal wrapper), `922_diploshic_diversity_refinement.py` (= 941 feature code), `874_diploshic_improvement_train.py`, `937_diploshic_classifier_refinement.py` (staged helper).
   - `shared_scripts/`: `929_diploshic_background_guard.py` (checks that runs use the bound demography/masks/code), `934_diploshic_recombination_distribution.py`, `936_diploshic_feature_support_audit.py`, `938_finalize_diploshic_refinement.py`, `944_diploshic_cap2_transition.py`.
   - `951_diploshic_resource_monitor.py` (`resource_monitor.sbatch`): resubmits failed simulation tasks with more memory/time, same parameters and seeds (scheduling only).
   - `956_diploshic_heldout_evaluation.py`, `957_plot_diploshic_heldout.R`, `958_export_diploshic_heldout_tables.R`: confusion matrices, AUC and precision/recall on the 1,500 held-out histories (300 per class). `plot_training_demographies.*`: training histories.
3. `3_coast_ancestral_refit/`: Coast ancestral was rerun with a reoptimized moments history.
   - `moments_refit/controller.py worker multistart|refine|profile <i>` (`CH4/selection_scans/coast_anc_singlepop_moments_stability_20261109`): 150 extra starts and refinements on the same SFS.
   - `root_software/` and `production_software/` (`CH4/selection_scans/diploshic_coast_anc_moments_refit_20261110`): same pipeline as step 2 with the new history (`refit_background_guard.py`, `neutral_diagnostics.py`, adapted `924`).
   - Active group roots are listed in `CH4/selection_scans/diploshic_active_group_results_20261110.json`.
4. `4_collect_and_threshold/`
   - `collect/prepare_tables.py`: collects the six frozen classifiers' empirical predictions and held-out metrics into `diploshic_six_group_comparison_20261110/results/empirical_predictions_all_groups.tsv`.
   - `typing_threshold/controller.py` with `cnn_audit.py`, `select_thresholds.py`, `threshold_core.py`: chooses the common score-odds typing threshold (grid 1-100, mean class F1 on the 270 early-stopping simulations per class, odds >= 3) -> 3. The H12 part of this audit is not used in the paper and is not included.
5. `5_reporting_rules/` (`CH4/selection_scans/hardsoft_colonization_hypotheses_20261112`)
   - `window_snp_counts/empirical.py` (from `h12_discoal_fixed50kb_20261120`): within-group segregating SNPs and callable fraction of each 50-kb window.
   - `h6_snp_poor_filter.py`: joins these to the predictions; `keep_primary` = >= 200 SNPs and >= 30% callable -> `results/H6_targets_with_SNP_counts.tsv`.
   - `h19_slide_figures.R`: counts and hard share under P(hard)+P(soft) >= 0.9 and the 3-fold rule -> `results/H19_diploshic_current_rules_counts.tsv`.
   - `h7_diploshic_detection_typing.py`: detection and typing accuracy on held-out simulations -> `results/H7_diploshic_detection_typing.tsv` (S10 Fig A-B).
   - `h16_six_group_overlap_current_rules.py` (10,000 chromosome-wise circular shifts) and `h16b_snp_matched_null.py` (permutation within SNP-density deciles) -> `results/H16_six_group_patterns.tsv` etc. (Fig 3B); `h16_upset.R` draws the exploratory UpSet.

Run commands: `python -I -B <script> <mode> <group> [task]` with `CH4/tools/diploshic_env/bin/python` (simulation, features, CNN) or `CH4/tools/coast_demography_env/bin/python` (moments); R scripts with `Rscript` (R 4.4.1).

## Key parameters

550-kb contexts, 11 subwindows, central 50-kb target, 132 features; mutation U(7e-9, 2.3e-8); recombination exponential (scale 4e-8) truncated at 8e-8; s log-uniform 0.001-0.1; fixation age U(0, 0.001) x 4N; soft f0 U(1e-8, 0.05); per class 2,430 train / 270 early stop / 300 held out; Adam 1e-3, batch 32, reflection, max 40 epochs, patience 5, seed 20261031; scoring requires >= 15% callable in every subwindow.

## Software

diploSHIC 1.1.0, TensorFlow 2.21.0, Keras 3.12.2, scikit-learn 1.7.2, scikit-allel 1.3.13, numpy 2.2.6, moments 1.6.1, discoal (source build), R 4.4.1 (ggplot2).

## Outputs used by figure/table scripts

- `hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv`, `H19_diploshic_current_rules_counts.tsv`, `H16_six_group_patterns.tsv`, `H7_diploshic_detection_typing.tsv`
- `<active group root>/results/evaluation1500/heldout_predictions.tsv` (used by `12_robustness`)
