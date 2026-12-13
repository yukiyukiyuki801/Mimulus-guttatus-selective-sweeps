# 09. HaploSweep: simulation evaluation and empirical hard/soft typing

Purpose: score every SNP with HaploSweep (iHSL and RiHSL), evaluate detection and hard/soft typing on Mimulus partial-sweep simulations, and type real sweep windows with the same reference libraries.

Manuscript items: Fig 3C (bottom) and 3D (HaploSweep windows), S11 Fig C-D, S9 Table (HaploSweep rows), S2 Data (HaploSweep columns). GEA overlap of HaploSweep windows is in `10_selection_statistics_and_GEA`.

All paths are absolute under `CH4 = /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4`.

## Inputs

- All-131 Beagle 5.4 phase, Porch polarization calls, group memberships, callability mask (shared upstream).
- Own-group single-population moments histories (`08_diploshic`).
- diPloSHIC 50-kb targets and SNP-poor filter (`H6_targets_with_SNP_counts.tsv`, `08_diploshic`).
- HaploSweep author code (ChenHuaLab/HaploSweep, commit e3f492d06fb6a018a089c7caa53fd07f16d5b3f0), compiled locally; msms 3.2rc (b163). Third-party source is not included.

## Steps

1. `1_empirical_scores/` (root `selection_scans/haplosweep_complete_sweeps_20261122`)
   - `controller.py empirical <i>` (84 group x chromosome cases from `prepare.py`): `scoring.py` builds polarized haplotype inputs with `inputs.py` (unpolarizable SNPs removed) and runs native HaploSweep `calc` through `native.py` (EHH cutoff 0.05, gap scale 20 kb, max gap 200 kb).
   - `paper_snp_audit.py paper_snp <1-6>`: pools the 14 chromosomes of each group, runs native `norm` (0.01 frequency bins, own genome) and exports per-SNP P(iHSL) and P(RiHSL) -> `runs/paper_snp_000<i>/SNP_pvalues.tsv.gz`. `paper_resources.py`, `resource_helpers.py` are job helpers.
   - The same controller also holds the complete-sweep simulation evaluation, which was stopped and is not used in the paper; only the `empirical` and `paper_snp` stages are used.
2. `2_mimulus_simulation_evaluation/` (root `selection_scans/haplosweep_paper_evaluation_20261122`)
   - `prepare.py` defines cohorts; only the six Mimulus cohorts (`kind = mimulus_baseline`) are reported. The human and equilibrium cohorts in the same design were not reported.
   - `controller.py worker <i>` -> `simulate.py`: msms with true phase, 550-kb loci, selected site at the center, sample sizes of each group (34-56 haplotypes), onset U(0, 2,000) generations, hard from one copy, soft from f0 U(1e-8, 0.05); `founder_gate.py` and the Java observers in `java_src/` (compiled against msms) keep sweeps with sampled frequency 0.05-0.95 and exactly one (hard) or >= 2 (soft) sampled founder lineages. 10,000 reference and 1,000 test histories per class and group.
   - `controller.py analyze <i>` -> `analyze.py`: native calc/norm, 200-nearest-reference votes in (|iHSL|, sign-selected RiHS) -> `runs/analyze_*/performance.tsv`, `AUC.tsv`, `reference_SNP_scores.tsv.gz`; `report.py` -> `results/detection.tsv`. `evaluation_fixture.py` checks the analysis on a fixture; `resume_monitor.py` restarts the monitor.
   - `six_group_summary.py` (run in the root) -> `results_summary/six_group_paper_scope_summary.tsv` (precision/recall of significant true SNPs, AUC; S11 Fig C).
3. `3_empirical_typing/` (root `selection_scans/haplosweep_empirical_typing_20261126`)
   - `run.sbatch` -> `type_real.py <group>`: significant SNPs (P(iHSL) < 0.01) typed by the 200-nearest-reference votes (hard if vote_HARD >= 3 vote_SOFT, soft if the reverse); windows = diPloSHIC targets passing the SNP filter; WZA on P(iHSL) with weights q(1-q), standardized within 20 SNP-count bins, empirical tail p; window type from summed votes of significant SNPs (hard >= 0.75, soft <= 0.25).
   - `plot_real.R` -> `results/hard_share_haplosweep_vs_diploshic.tsv` (S11 Fig D).

Commands: `CH4/tools/diploshic_env/bin/python <script> <stage> <i>` (see `.sbatch`); R scripts with `Rscript` (R 4.4.1).

## Outputs used by figure/table scripts

- `haplosweep_empirical_typing_20261126/results/window_summary.tsv`, `SNP_summary.tsv`, `windows_<group>.tsv`, `hard_share_haplosweep_vs_diploshic.tsv`
- `haplosweep_paper_evaluation_20261122/results/detection.tsv`, `results_summary/six_group_paper_scope_summary.tsv`

## Software

HaploSweep (commit e3f492d), msms 3.2rc b163 (Java), Python 3 with numpy, pandas, scipy, R 4.4.1.
