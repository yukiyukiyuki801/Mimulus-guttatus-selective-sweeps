# 10. Additional selection statistics and environmental association

Purpose: test whether diPloSHIC sweep windows are enriched for other selection signals (FST, PBS, XP-EHH, SweepFinder2 CLR, FIS, low pi, Tajima's D and dxy) and for genotype-environment association (GEA), and compare diPloSHIC with HaploSweep windows.

Manuscript items: Fig 3D-E, S12 Fig A-C, S10 and S11 Tables, S2 Data (GEA, FST and PBS columns).

All paths are absolute under `CH4 = /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4`.

## Inputs

- 25-kb window statistics (pixy pi, thetaW, Tajima's D, Hudson FST, dxy; PBS trios; author WZA on BayPass scores; >= 30% callable): `selection_scans/window_stats_25kb_callable30_20261108`. Its code is in `07_diversity_ld_load/01_diversity_25kb` and is not duplicated here. `selection_scans/pbs_moments_joint_trios_20261119/inputs/empirical_pbs.tsv.gz` is a copy of its `pbs_stats_25kb.tsv.gz`.
- diPloSHIC targets, SNP filter and calls (`H6_targets_with_SNP_counts.tsv`, `08_diploshic`); HaploSweep WZA windows (`09_haplosweep`).
- Pair-only Beagle phases and original called genotypes of the Relate inputs (`11_allele_ages_and_selection_strength`).
- Structured SLiM neutral libraries (`12_robustness/3_structured_slim`) and frozen discoal training histories (`08_diploshic`) for the SweepFinder2 nulls.
- 55 GEA populations (`12_robustness/9_population_gradient/population_definition`), WorldClim climate, filtered SNP VCFs and fourfold annotation (shared upstream).

## Steps

1. `1_gea_baypass/` (BayPass, output root `CH4/gea_baypass_55pop_maf05_is`; scripts from `CH4/scripts`)
   - `489_prepare_gea_baypass55_env_pca.R`: climate PCA of 19 WorldClim variables at plant coordinates, averaged per population; PC1-3 scaled as covariates.
   - `501_prepare_gea_baypass55_fast_plink.sbatch`, `502_fix_gea_baypass55_unique_ids_from_filtered.sbatch` (helpers `501_gea_baypass55_plink_helpers.py`, `491_split_gea_baypass55_chunks.py`, `492_sample_gea_baypass55_omega_subset.py`): population allele counts.
   - `504_...4fold_overlap_omega_1M.sbatch`, `505_...index_4fold_overlap_omega_1M.sbatch`, `493_run_gea_baypass55_omega.sbatch` (with the 505 output as `GFILE`): covariance matrix from 589,818 fourfold SNPs.
   - `527_prepare_gea_baypass55_maf05_inputs.sbatch` (`526_...py`): MAF >= 0.05 genome-wide SNP inputs; `528_run_gea_baypass55_maf05_is_chunk_array.sbatch`: BayPass importance-sampling covariate model per chunk, each PC separately, with the fixed omega; `532_postprocess_gea_baypass55_maf05_is.sbatch` (`529_merge_...py`, `530_summarize_...py`): merged per-SNP Bayes factors. The 25-kb author WZA on these scores is computed in `07_diversity_ld_load/01_diversity_25kb/gea.py`.
2. `2_sweepfinder2/`
   - `empirical_scans/` (`selection_scans/sweepfinder2_six_groups_20261026`): `863_sweepfinder2_workflow.py` stages; `empirical_inputs.sbatch` -> `864_sweepfinder2_empirical_inputs.py` (folded counts of SNPs called in >= 80% of the group's plants), `background_spectra.sbatch` -> `869_sweepfinder2_spectrum_projection.py` (genome-wide group spectrum), `chromosome_scans.sbatch` -> `865_sweepfinder2_scan_worker.py` (2-kb grid in the central 50 kb of each 550-kb context), `867_sweepfinder2_collect.py` -> `results/calibrated_window_scores.tsv` (raw CLR used for Fig 3E tails).
   - `two_nulls/` (`selection_scans/sweepfinder2_two_nulls_20261120`): `controller.py <stage> <i>` with `prepare.py`, `neutral.py` (null A: 500 new discoal neutral 550-kb histories per group under the training history, via `diploshic_msTools.py`; null B: 500 structured SLiM neutral histories), `spectrum_projection.py`, `report.py` -> `results/primary_point_q99_summary.tsv` (S12 Fig A).
3. `3_pbs_at_sweeps/pbs_at_sweeps.py`: enrichment of each trio branch's PBS top 5%/1% in diPloSHIC sweep windows, 1,000 chromosome-wise circular shifts -> `pbs_moments_joint_trios_20261119/continuation_20261204/results/pbs_top_tail_enrichment_diploshic.tsv` (S12 Fig C). The joint-trio moments PBS calibration in the same root was stopped and is not used.
4. `4_enrichment_at_sweeps/` (`selection_scans/sweep_window_stat_enrichment_20261205`)
   - `xpehh.sbatch` -> `xpehh_export.py <pair> <chr>` and `xpehh_scan.R <pair> <chrom> <workdir> 4` (rehh `scan_hh`, derived vs ancestral, unpolarized); `xpehh_combine.R` standardizes genome-wide and summarizes per 25-kb window.
   - `het_fis.py`: observed heterozygosity and FIS per 25-kb window from original called genotypes.
   - `enrich.py`: pi, Tajima's D, FST, dxy and CLR tails in diPloSHIC sweep windows, and diPloSHIC-HaploSweep overlap -> `stat_tail_enrichment_diploshic.tsv`, `clr_tail_enrichment_diploshic.tsv`, `diploshic_haplosweep_overlap.tsv` (Fig 3D).
   - `enrich2.py`: XP-EHH, FIS, heterozygosity and gene-density controls -> `extra_stat_tail_enrichment_diploshic.tsv`.
   - `combine.py` -> `all_enrichment_at_diploshic_sweeps.tsv` (Fig 3E, S10/S11 Tables).
   Tail tests: group's genome-wide 5% tail (1% for GEA), each 25-kb half assigned to its 50-kb target, 10,000 (PBS 1,000) chromosome-wise circular shifts of sweep labels.
5. `5_gea_overlap/h18_gea_overlap_diploshic_haplosweep.py`: GEA top-1%/5% windows in diPloSHIC, HaploSweep and union windows -> `hardsoft_colonization_hypotheses_20261112/results/H18_GEA_overlap_diploshic_haplosweep.tsv` (S12 Fig B, Fig 3E GEA row).

Commands: Python with `CH4/tools/diploshic_env/bin/python` (see each `.sbatch`), R scripts with `Rscript` (R 4.4.1), BayPass `g_baypass` on PATH.

## Software

BayPass 2.31 (`g_baypass`), PLINK, SweepFinder2 1.0, discoal (source build, see `08_diploshic`), rehh 3.2.3, R 4.4.1, Python 3 with numpy, pandas, scipy. pixy 2.2.4 is used upstream in `07`.
