# 06 Demography

Purpose: estimate effective size through time (SMC++), two-population histories of each ancestral/derived pair (fastsimcoal2), and the one-population moments histories used to simulate diPloSHIC training data.

Manuscript items: Fig 2A; S7 Fig; S8 Fig; S6 Table; S7 Table; S1 Text Methods S2. Figure and table scripts: `figures_and_tables/scripts/fig2_six_groups.R`, `S6_demography.R`, `S7_fsc_demography.R`, `tab_S6-S7_fsc.R`.

All paths are absolute paths on the Yale McCleary cluster (project root `/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4`, written `CH4`). Each controller expects to sit in a `software/` folder of its original analysis root and reads `design/*.json` files next to it (copies included where they define the run).

Common settings: mutation rate 1.5e-8 per site per generation; one generation per year.

## smcpp (Fig 2A, S7 Fig A-B)

Inputs: Hutchinson and lab all-sites VCFs, the fourfold site annotation, and the six focal-group sample lists (from `01_variant_calling_and_site_filtering` and `03_sample_classification_and_structure`).

1. `00_sample_selection/250_select_smcpp_three_clade_samples.R` – 30 representative plants per clade (topology split, seed 20260617).
2. `01_fourfold_genotype_blocks/software/controller.py launch` (then `monitor`) – extracts observed fourfold genotypes per chromosome and source (DP >= 3, partial diploids set missing, >= 80% complete individuals per dataset) into per-block files. These blocks were built in a run that also produced Stairway Plot inputs; only the extraction and block stages are used here. `design/datasets.json` lists sample memberships.
3. `02_six_group_fits/software/controller.py launch` (then `monitor.sh`) – the six focal groups. `input.py` encodes SMC++ input (missing and non-fourfold positions stay missing); `native.py`/`run_native.py` run SMC++ with -w 10, 10 knots, 30 EM iterations, timepoints 10 to 1,000,000, penalties 4, 5 and 6 on 11 chromosomes; `score.py` computes held-out likelihood on Chr_03, Chr_08 and Chr_13; the best penalty is refit on all 14 chromosomes. `native.py` applies the declared Ne bounds (1 to 100 million) because SMC++ 1.15.4 parses but does not apply --Nmin/--Nmax. `resume_hooks.py`/`prepare_restart.py` resume from checkpoints. `export_curve.py` writes curves.
4. `03_clade_fits_and_curves/software/controller.py launch` (then `monitor.sh`) – the three clades from the 30-plant subsets with the same settings, imports the six group fits, and runs `finalize_report.py` and `plot_comparisons.R` (writes `results/comparison_source_*.tsv.gz`).
5. S7 Fig B penalty curves were exported from each tuning `model.final.json` with `export_curve.py` (no separate wrapper script).

The penalty with the highest held-out likelihood is refitted on all 14 chromosomes.

## fsc (S8 Fig, S6 Table, S7 Table)

Inputs: the 662-sample fourfold all-sites VCF (`diversity_4fold_callable_no_maf_662_corrected/vcf/guttatus_662.fourfold.callable.no_maf.merged.vcf.gz`) and focal-group sample lists.

1. `01_north_block_extraction/controller.py prepare`, `extract <i>`, `assembly` – North joint SFS per 1-Mb block (`observables.py`); 20 x 20 projected, folded, explicit invariant sites, 20% of blocks held out. This controller also contains SLiM simulation stages that are not used.
2. `02_pair_sfs_extraction/controller.py setup`, then `launch` – same construction for all three pairs (`build.py`, `support.py`, `native_coordinates.py`, `data_observables/observables_<pair>.py`, `annotation_qa.py`). `design/pairs.json` gives sample sizes and seeds.
3. `models/` – fastsimcoal2 template and estimation files for SI, IM, AM and SC with three Ne epochs per group (North shown; Coast and South use the same models). Search ranges: diploid Ne 100-10,000,000; split 1,000-5,000,000 generations; migration 1e-8-1e-3.
4. North: `03_north_fsc_original/workflow.py launch` (100 starts per model, refinement, rescoring; `native_fixture.py` checks), then `04_north_reoptimization/controller.py launch` (`prepare.py`, `fixtures.py`; 160 starts, 40 refinements, 5 x 5 million genealogy scores, 100 block bootstraps).
5. Coast: `05_coast_fsc/controller.py launch` (400 starts, refinement, scoring, 100 block bootstraps).
6. South: `06_south_fsc_original/controller.py launch`, then `07_south_reoptimization/controller.py launch` (`prepare.py`, `fixtures.py`, `comparison.py`; 100 new starts per model, refinement, 100 block bootstraps).

Each controller submits workers (30 CPUs) and a monitor that releases later stages. Outputs used by figures: `results/model_comparison.tsv`, `results/bootstrap_joint_estimates.tsv` and `results/bootstrap_conditional_intervals.tsv` in `fsc_north_reoptimization_20261109`, `fsc_coast_fourfold_N3_20261110` and `fsc_south_reoptimization_20261110`.

## moments_diploshic_backgrounds (S7 Fig C)

1. `01_six_group_fits/` – `940_diploshic_literature_pipeline.py moments_inputs <group>` builds the folded one-population SFS from 550-kb genomic contexts (`native_statistics.py`; projected to 20 chromosomes; training and held-out blocks), `own_moments.sbatch` runs `940_... fit` (calls `871_diploshic_single_clade_moments.py`: constant, two-epoch and three-epoch models, 12 starts each), and `940_... moments_report` selects the model by AIC. Batch files: `moments_inputs.sbatch`, `own_moments.sbatch`, `moments_report.sbatch`.
2. `02_coast_anc_refit/controller.py prepare`, `launch` – Coast ancestral reoptimization (100 three-epoch and 50 two-epoch starts, 15 refinements) on the same SFS; this history replaced the first Coast ancestral fit. `multistart.sbatch` and `refine.sbatch` are the worker batch files.
3. `03_table_export/plot_training_demographies.py` – writes `selection_scans/diploshic_single_cnn_s001_20261101/figures/diploshic_training_demographies_six_groups.tsv` from each group's `background.json`.

## Software

SMC++ 1.15.4; fastsimcoal2 2.7.0.93 (`fsc27093`); moments 1.6.1 (numpy 2.5.4, scipy 1.16.3, Python env `tools/coast_demography_env`); BCFtools 1.21; R 4.4 (R-bundle-CRAN/2024.06).

## Notes

- Not included: Stairway Plot runs (not in the paper), the three-clade and six-group unpooled FSC runs, and superseded SMC++ runs.
- The SMC++ whole-species allocator repair in `native.py` applies only to the 662-sample *M. guttatus* fit, which is not in the paper.
