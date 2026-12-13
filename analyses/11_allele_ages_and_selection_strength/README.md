# 11. Allele ages and selection strength

Purpose: date the derived allele of one marker per sweep window with Relate and compare its age with the ancestral/derived split
(pre-split, post-split or ambiguous), estimate recent selection coefficients and allele-frequency trajectories with CLUES2, and
measure with simulations how often Relate calls truly pre-split alleles post-split.

Manuscript items: S15 Fig A-F, S12 Table, S13 Table, S3 Data (CLUES2 per marker), and the Relate age-recovery row of S14 Table.
Methods section "Allele ages and selection strength" and S1 Text "Relate and CLUES2".

All scripts use absolute paths under the project root `CH4 = /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4`. Analysis roots named
below are folders in `CH4/selection_scans/` unless noted. Most controllers are self-scheduling: a `monitor` (or `tick`) stage
submits Slurm array jobs for each stage and resubmits a failed case with more memory or time (`shared/20261106_resource_autorecovery.py`).
Single stages can also be run directly as `python controller.py <stage> <case_id>`.

## Inputs from other analyses
- Group memberships and the six-group popmap (`window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv`).
- Called VCFs per chromosome, SNPable/failed-variant masks, and *M. glabratus* (Porch) homozygous calls for polarization.
- diPloSHIC window calls: frozen empirical predictions (`diploshic_active_group_results_20261110.json`, roots in
  `diploshic_single_cnn_s001_20261101`) and the reported-window table with the SNP filter
  (`hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv`; >= 200 SNPs, >= 30% callable).
- fastsimcoal2 demography (see the demography analysis): split intervals and point histories from `CH4/fsc_north_reoptimization_20261109`,
  `CH4/fsc_coast_fourfold_N3_20261110` and `CH4/fsc_south_reoptimization_20261110` (selected model of each pair); the North Relate initial
  size (fastsimcoal2 root size) from `CH4/fsc_north_corrected_fourfold_20261107`.
- For the frequency step of `q2_allele_origin.py`: the six-group phased VCF (`h12_results_collected/.../beagle_phased.vcf.gz`, for allele
  states) and the unphased SNPable-filtered VCF (`ld_decay_six_focal_poplddecay_snpable_filtered/vcf/by_chr`, for missing calls).

## 1. Relate genealogies and mutation ages (`relate/`)
Each ancestral/derived pair is phased and analyzed jointly (North 92, Coast 80, South 90 haplotypes).

North
1. `relate/north_base/20261107_north_relate_mutation_ages.py` (root `relate_north_current_windows_20261107`). Stages `prepare`,
   `input <chr>` (pair-only Beagle 5.4 phasing/imputation with a constant 4 cM/Mb map, original called genotypes restored, Porch
   polarization, callable distances), `ancestral_mask <chr>`, `initial <chr>`, `coalescence`, `markers <window>` (iSAFE and
   maximum-FST markers per window), `ages <marker>`. Its genealogies are the source
   of the North CLUES2 focal subtrees (section 3). Its input, mask and marker stages are reused by step 2.
2. `relate/north_fsc_initialized/` (root `relate_north_fsc_initialNe_sensitivity_20261108`): `prepare.py`, then
   `controller.py tick` / `monitor`, or stages `initial`, `coalescence`, `mapping`, `age`, `report`. Reruns Relate on the same inputs
   with `-N` set to the fastsimcoal2 root size, 10 iterations of EstimatePopulationSize, and re-dates the same markers. These are the North
   ages used in the paper. `controller.py` loads `software/legacy_workflow.py`, a byte-identical copy of the step-1 script
   (sha256 ac5294f7...); it is not duplicated here.
3. `relate/north_ranked_ages/controller.py report 1` (root `relate_north_split_CI_ranked_plots_20261109`): collects the step-2 ages
   into `results/ranked_marker_ages.tsv` (the figure part of this controller is not used).

Coast and South
4. `relate/coast_south/` (root `relate_coast_south_extension_20261110`): `prepare.py` (prepares both pairs), then `controller.py <stage> <pair> <id>`
   with stages `input`, `mask`, `initial`, `coalescence`, `markers`, `mapping`, `age`, `dating_report` (or `tick`/`monitor`).
   Same workflow as North; `-N` = the fastsimcoal2 root size of each pair. `native_workflow.py` adapts the North script, which the
   root keeps as `software/north_source_reference.py` (identical to step 1). Output `<pair>/results/candidate_mutation_ages.tsv`.

Split comparison
5. `relate/three_pair_split_comparison/compare.py` (root `relate_three_pair_FSC_comparison_20261111`): joins the three age tables
   with each pair's FSC 100-bootstrap split interval; pre if age lower95 > split upper95, post if age upper95 < split lower95,
   otherwise ambiguous. Output `results/dated_marker_classifications.tsv`.

Key settings: Relate v1.2.4 (static x86_64 build), mu 1.5e-8, 1 generation = 1 year, recombination 4e-8 per bp, coalescence bins
2,8,0.2; SampleBranchLengths 200 samples, burn-in 100, thin 2 (50 retained), 100 uniform ages within each retained branch; a mutation
shared by several windows is sampled once. iSAFE 1.1.1 (commit 1df65e20) on the 550-kb context, default settings with adaptive donor
haplotypes, central-window frequency < 0.95; the top-1 SNP is the marker. Beagle 5.4 (beagle.29Oct24.c8e.jar).

## 2. Pre/post-split origin on the reported windows (`q2_current_windows/`)
Run with Python 3.12 (`tools/slim_origin_env`) and BCFtools 1.21.
1. `q2_allele_origin.py` (writes `hardsoft_colonization_hypotheses_20261112/results/Q2_marker_origin.tsv`): adds focal and
   partner frequencies of the dated derived allele from original calls, partner state (absent/rare < 0.10/common), the
   private-young category, and 1-Mb blocks. It also reads H12 peaks and alternative split times (`F1_*`, `T1_*`, `T2_*` in the same
   results folder) for columns and outputs that the paper does not use.
2. `q2_current.py` (root `q2_clues2_current_windows_20261205`): keeps reported windows (SNP filter, P(hard)+P(soft) >= 0.9,
   3-fold type rule), keeps markers whose dated derived allele is focal-enriched, counts unique mutations once per group, and
   bootstraps derived minus ancestral differences over 1-Mb blocks (1,000 replicates, seed 20261205).
3. `q2_false_post_adjust.py`: subtracts the simulated false-post rate (section 4) to give the post-split excess.
Outputs used by the figure/table scripts: `results/Q2_current_windows_markers.tsv`, `results/Q2_current_windows_summary.tsv`.

## 3. CLUES2 selection coefficients and trajectories (`clues2/`)
Run with Python 3.12 (`tools/clues2_env`: numpy 2.5.4, scipy 1.18.1, numba 0.68.0). CLUES2 author code, commit b20dc5df
(github.com/avaughn271/CLUES2); the project files here wrap it (input conversion, called-tip pruning, streaming likelihood) without
changing its likelihood or HMM.

North
1. `north_focal_backgrounds/20261107_north_fst_clues.py subtree <1|2>` and `coalescence <1|2>` (root
   `clues2_north_fst_trajectories_20261107`): RelateExtract SubTreesForSubpopulation on the step-1 North genealogies for the
   ancestral and derived group, `repair_empty_mut_annotations.py` canonicalizes the mutation files, then focal-only
   EstimatePopulationSize (10 iterations, 32 CPUs). Only these focal backgrounds (and a few already sampled focal trees) are reused;
   the FST-marker fits in that root are not part of the paper.
2. `north_selection/controller.py` (root `clues2_north_isafe_recent_selection_20261108`): `audit_candidates.py` picks the
   highest-ranked iSAFE candidate per window with >= 90% called plants in both groups, focal derived frequency >= 0.5 and >= 0.20
   above the partner; stages `prepare <marker>` (200 branch samples, burn-in 100, thin 5 -> 20 trees; uncalled plants pruned,
   `called_tree_input.py`) and `fit <case>` (constant s over 0-50,000 generations and two epochs 0-20,000 / 20,000-50,000;
   `--noAlleleTraj`; `inference_optimizer_refine.py` reruns only nonconverged fits). Output `results/selection_coefficients.tsv`,
   `selected_marker_audit.tsv`, `window_candidate_status.tsv`.
3. `north_trajectories/controller.py trajectory <case>`, then `report` (root `clues2_north_isafe_recent_trajectories_20261108`):
   trajectories at the fixed MLE of the AIC-preferred model. Output `results/trajectory_marker_summary.tsv`,
   `results/all_frequency_summaries.tsv.gz`.

Coast and South (roots `clues2_coast_isafe_recent_20261111`, `clues2_south_isafe_recent_20261111`)
4. `clues2/<pair>/controller.py <stage> <id>` (or `monitor`): stages `audit`, `subtree`, `coalescence` (`native_background.py`,
   from the section-1 Coast/South genealogies), `prepare`, `fit` (`native_selection.py`), `selection_report`, `trajectory_fixture`, `trajectory`,
   `trajectory_report`. Same settings as North; selection and trajectories are in one root. Coast and South copies differ only in
   pair-specific names and paths.

Settings: h = 0.5, |s| <= 0.1, df 450, mu 1.5e-8, 1 generation = 1 year, 20 trees, native 95% normal-approximation intervals;
two-epoch model preferred when its AIC is lower by > 2.

Reported windows
5. `current_windows/clues2_current.py` (root `q2_clues2_current_windows_20261205`): restricts the three fits to reported
   windows, records windows without a fitted marker and why, and bootstraps derived minus ancestral median s_recent over 1-Mb blocks
   (1,000, seed 20261205). Outputs `results/CLUES2_current_windows_markers.tsv`, `CLUES2_current_windows_summary.tsv`,
   `CLUES2_current_windows_der_vs_anc.tsv`.

## 4. Relate age recovery in simulations (`q7b_age_recovery/`)
Root `relate_age_recovery_presplit_20261123`. Python 3.12 (`tools/slim_origin_env`: msprime 1.4.4, pyslim 1.1.1, tskit 1.0.3),
SLiM 5.2.
1. `q7b_design.py`: case list per pair x focal group (100 pre-split standing, 50 post-split standing, 50 new mutations, 50 old fixed
   sweeps; 1,500 cases).
2. `q7b_neutral.py <pair> <1..100>` then `q7b_neutral.py <pair> estimate` (`slurm/neutral.sbatch`): 100 neutral 550-kb regions per
   pair under the FSC point history, Relate on each, one joint EstimatePopulationSize -> `design/neutral_coal_<pair>.coal`.
3. `q7b_run.py <case>` (`slurm/worker.sbatch`, array 0-1499): msprime to selection onset, SLiM sweep in the focal group
   (`sweep.slim`; local selection, s log-uniform 0.001-0.1, mu U(7e-9, 2.3e-8), r exponential(4e-8) <= 8e-8, Q = 20), then Relate
   with the real-data settings and the true selected SNP dated. `c4b_common.py` supplies the callability-mask donors.
   `q7b_common.py` holds shared definitions (FSC parameter files, split intervals, priors).
4. `q7b_summarize.py`: outputs `results/q7b_runs.tsv` (S15 Fig D) and `results/q7b_true_origin_by_group.tsv` (S15 Fig E, false-post
   rate in S12 Table, S14 Table row).

## Outputs read by the figure and table scripts
`S14_allele_age.R`, `tab_S12-S13_allele_age.R`, `tab_S14_robustness.R` read: `q2_clues2_current_windows_20261205/results/*`,
`relate_age_recovery_presplit_20261123/results/q7b_runs.tsv` and `q7b_true_origin_by_group.tsv`, the three
`selection_coefficients.tsv`, and the three trajectory summaries listed above.

## Notes
- Not included: plotting/QA scripts of the analysis roots (figures come from the manuscript scripts), test fixtures, input audits,
  `q7b_eligibility_check.py` (design check), `review_completed_results_20261108.py` (text summary).
