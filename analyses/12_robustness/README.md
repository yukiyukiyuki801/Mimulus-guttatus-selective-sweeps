# 12. Robustness of the hard-share contrast

Purpose: test whether differences in hard share between ancestral and derived groups can come from classifier error, training demography, sampling, sample size, selfed lab lines, inversions, allele surfing, shared standing variation or introgression.

Manuscript items: Fig 4A-E, S12 Fig A, S14 Fig (55 populations), S16 Fig A-F, S14 Table.

All code uses absolute paths under `CH4 = /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4`. Current reporting rule throughout: 50-kb targets with >= 200 within-group SNPs and >= 30% callable (`H6_targets_with_SNP_counts.tsv`, folder `08_diploshic`), sweep if P(hard)+P(soft) >= 0.9, hard if P(hard) >= 3 P(soft), soft if the reverse.

## Inputs

- Frozen diPloSHIC classifiers, held-out predictions, features and observation banks (`08_diploshic`; active roots in `selection_scans/diploshic_active_group_results_20261110.json`).
- fastsimcoal2 split intervals and moments histories (`06_demography`); Relate-dated sweep markers (`11_allele_ages_and_selection_strength`); window fdM tables and genome-wide Dsuite results (introgression analysis, `species_level_introgression_20261113`).
- Shared VCFs, callability masks, the all-131 Beagle phase, sample metadata and coordinates.

## Folders (run order within each)

1. `1_current_rule_tables/` (`selection_scans/robustness_current_rules_20261205`): applies the current rule to saved probabilities.
   - `accuracy_current.py` -> `diploshic_heldout_AUC.tsv`, `diploshic_heldout_confusion_4class_argmax.tsv` (Fig 4A).
   - `structured_current.py` -> `structured_sims_current_rule.tsv` (Fig 4C; histories from `3_structured_slim`).
   - `pooling_current.py` -> `pooling_current_rules_summary.tsv` (Fig 4D; probabilities from `6_single_sites`).
   - `c4b_current.py` -> `c4b_expansion_current_rules.tsv` (Fig 4E; calls from `2_range_expansion`).
   - `c5_current.py` (`c5_current.sbatch`) -> `c5_sample_size_current_rules.tsv` (S16 Fig B; observations from `4_sample_size`).
   - `c1_current.py` (`c1_current.sbatch`) -> `c1_corrected_current_rules_summary.tsv` (S16 Fig A): adjusted classify-and-count by non-negative least squares on the held-out confusion matrix (discoal; structured SLiM as sensitivity), 1,000 paired 1-Mb block bootstraps.
2. `2_range_expansion/` (`hardsoft_colonization_hypotheses_20261112`, test C4b v4): 1-D stepping-stone expansion with selfing.
   - `c4b_A4_array.sbatch`, `c4b_A5_array.sbatch`: neutral expansions (`c4b_A4_neutral_calibrated.py`, msprime) + `c4b_features_classify.py` + `c4b_neutral_adequacy.py sim`; `c4b_neutral_adequacy.py empirical` for real-data summaries.
   - `c4b_calibrate_and_launch_v4.py`: rejection ABC (closest 10% of 6,000 runs on pi, thetaW, Tajima's D, singletons, FIS, LD), then submits `c4b_v4_array.sbatch` (`c4b_v4_slim.py` + `c4b_expansion_v4.slim`: 100 neutral, 200 single-origin and 200 standing-variant sweep runs per region; s log-uniform 0.001-0.05), each scored with the frozen classifiers after empirical masks (`c4b_common.py`).
3. `3_structured_slim/`: structured, partially selfing SLiM neutral/hard/soft libraries (500 per truth and group) and their scoring by each group's own classifier. See `3_structured_slim/README.md`.
4. `4_sample_size/` (test C5): `c5_array.sbatch` runs `c5_observations.py <group> <chr> work/c5` (rebuilds genotype observations exactly as in `08_diploshic`) and `c5_features.py <group> <chr> <n_keep> work/c5` (five downsamples of the larger group of each clade to its partner's size).
5. `5_classifier_swap/`: `h14_classifier_swap_current_rule.py` (all six classifiers on every group's features; Fig 4B, S14 Table) and `h13_crossdemography_current_rule.py` (classifiers on other groups' held-out simulations; S14 Table); `h13_h14_plot.R` exploratory plot.
6. `6_single_sites/` (`selection_scans/geographic_pooling_reprediction_20261122`): `controller.py` with `prepare.py`, `pooling.py`, `report.py`: single sampling sites (sites within 10 km merged, >= 4 plants) and ten random same-size draws from the same group, re-predicted with the frozen classifier.
7. `7_selfed_lines/{north_anc,south_anc,south_der}/`: `make_design.py`, then `compute.sbatch` -> `compute.py <chr>` (re-prediction without G2+ selfed lines and 20 same-size random draws), then `summarize.py` -> `results/summary_by_subset.tsv` (Fig 4, S14 Table). Roots `diploshic_noG2plus_north_anc_20261205`, `diploshic_south_anc_noG2plus_20261204`, `diploshic_noG2plus_south_der_20261205`.
8. `8_retabulation/` (`selection_scans/current_rule_retabulation_20261207`)
   - `upstream_per_marker/`: `b8_b9_ne_inbreeding.py` (harmonic-mean Ne over 0-250,000 generations from the training histories; F = 1 - Ho/He at 300,000 random sites), `b2_b4_gradient_surfing_pop55.py` (`b2_b4_array_pop55.sbatch`; marker-frequency clines vs distance from the core, null of up to 200 frequency-matched SNPs), `b1_b3_allele_origin_geneflow.py` (partner frequency of focal-enriched alleles).
   - `t1_t2_t5_hard_share_inversions_ne_f.py` -> `hard_share_by_rule.tsv` (S12 Fig A), `B12_inversions_hard_share_current_rules.tsv` (inversions +-0.5 Mb, S16 Fig E), `B8_*`, `B9_*`, `B8_B9_spearman_descriptive.tsv` (S16 Fig D).
   - `t3_b4_surfing_current_rules_pop55.py` -> `B4_surfing_current_rules_pop55.tsv` (S16 Fig F).
   - `t6_b1_shared_standing_current_rules.py` -> `B1_shared_standing_current_rules.tsv`; `t7_b7_introgression_current_rules.py` -> `B7_window_fdM_current_rules.tsv`, `B7_candidate_windows_current_rules.tsv` (S14 Table; 10,000 circular shifts, seed 20261114).
9. `9_population_gradient/` (`selection_scans/population_sweeps_pop55_20261208`)
   - `population_definition/190_make_cladeaware_max20_diversity_inputs.py`: the 55 populations (sites of one clade within 50 km merged, split above 20 plants, dropped below 4; S14 Fig).
   - `s0_unit_sets.py` (8-plant units, 5 draws, same-size controls, seed 20261115), `s2_array.sbatch` -> `s2_unit_features.py`, `parity.sbatch`, `s3_array.sbatch` -> `s3_predict.py` (both classifiers of the clade), `s4_summary.sbatch` -> `s4_summarize.py`; `monitor.py` chains the stages.
   - `t4_current_rules.py` then `t4b_lineage_control.R` (`lmer(hard share ~ distance + (1 | lineage))`, Satterthwaite p) -> `population_distance_correlations_current_rules.tsv`, `population_lineage_controlled_current_rules.tsv`, `population_unit_vs_control_current_rules.tsv` (S16 Fig C). `s5_lineage_control.R` is the earlier all-rule version.

Commands: Python scripts are run as `python -I <script> [args]` with `CH4/tools/diploshic_env/bin/python` (features, CNN) or `CH4/tools/slim_origin_env/bin/python` (SLiM, msprime, cyvcf2); R scripts with `Rscript` (R 4.4.1). The `.sbatch` files hold the exact array commands.

## Software

SLiM 5.2, msprime 1.4.4, pyslim 1.1.1, tskit 1.0.3, Beagle 5.4 (29Oct24.c8e), diploSHIC 1.1.0, TensorFlow 2.21.0, scikit-learn 1.7.2, scipy, R 4.4.1 with lme4 and lmerTest.

## Outputs used by figure/table scripts

`robustness_current_rules_20261205/results/*`, `hardsoft_colonization_hypotheses_20261112/results/H13_*`, `H14_*`, `current_rule_retabulation_20261207/results/*`, `population_sweeps_pop55_20261208/results/population_*_current_rules.tsv`, and the three selfed-line roots' `results/summary_by_subset.tsv`.
