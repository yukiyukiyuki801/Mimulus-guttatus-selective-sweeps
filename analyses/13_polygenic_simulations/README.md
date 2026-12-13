# 13. Polygenic adaptation simulations (SLiM)

Purpose: simulate polygenic adaptation to a shift in the trait optimum under the fitted two-population fastsimcoal2 histories of North and South, and count hard and soft sweeps in the ancestral and derived groups.

Manuscript items: Fig 5A-C, S17 Fig, S18 Fig (Methods "Polygenic adaptation simulations"; S1 Text Methods S5).

Original location: `CH4/selection_scans/polygenic_twopop_fsc_20261129/` (`software/`, `design/`).

## Inputs
- Selected fastsimcoal2 joint histories (read directly from the `.par` files; see the FSC analysis folder):
  - North: `CH4/fsc_north_reoptimization_20261109/results/models/<selected model>/best_joint_MLE.par`
  - South: `CH4/fsc_south_reoptimization_20261110/results/models/<selected model>/best_joint_MLE.par`
- Sample sizes are set in `run_twopop.py` (North 18/28, South 23/22 diploids, ancestral/derived).

## Model (in `scripts/run_twopop.py` and `scripts/run_branch.py`; the SLiM script is generated inside them)
- Additive trait, 20 unlinked 50-kb loci, trait mutation rate 0.1 x 1.5e-8 per bp per generation, effects Normal(0, sigma) with sigma 0.01, 0.1 or 0.5.
- Gaussian stabilizing selection, Vs = 1, fitness relative to the best individual in each population.
- Burn-in 4 N (root), Q = 20 scaling, no structure or selfing, fitted migration kept.
- Optimum shift in both groups 8,000 or 20,000 generations ago (`TP_TON`).
- Derived bottleneck settings: none, weak (4x larger), fitted, strong (0.25x).
- Sweep = positive-effect allele with sample frequency >= 0.5 and >= 0.25 above its frequency at the shift; soft = >= 2 lineages at the shift each with >= 5% of carrier copies (traced in the tree sequence).
- `run_branch.py` shares the burn-in and pre-shift history across all treatments of one (clade, sigma, replicate) and is resumable.

## Steps (run from the analysis root; job lists in `design/`, one line = clade sigma replicate)
1. Main grid, 8,000-generation onset, 4 bottleneck x 6 shift settings, 50 replicates:
   `sbatch --array=0-299 slurm/branch.sbatch` (list `design/jobs.txt`) -> `results/`.
2. States for the 20,000-generation onset: `sbatch slurm/branch_Ton20000.sbatch` (list `design/jobs_Ton20000.txt`) -> `work_Ton20000/`.
3. Broadened grid (fitted bottleneck; derived shift 2/5/10/20 SD x ancestral/derived ratio 0.2-5):
   - first 20 replicates: `LIST=design/jobs_broad8k.txt sbatch slurm/broad.sbatch` and the same for `jobs_broad20k.txt` (output folder, onset and state folder are passed at submission through the environment variables `TP_TEST`, `TP_TON` and `TP_WORK_TEST` read by `run_branch.py`; 20k runs reuse the states in `work_Ton20000/`; the list `jobs_broad20k_after_old.txt` covers tasks run after the old 20k states finished);
   - extension to 50 replicates, step change only: `LIST=design/jobs_broad{8k,20k}_to50_*.txt sbatch slurm/broad_step.sbatch`.
   - Outputs `results_broad8k/`, `results_broad20k/`. `broad.sbatch` also ran gradual-shift treatments (`*_grad`); these are not used.
4. No-shift (drift) controls for every setting: `sbatch --array=0-599 slurm/noshift_all.sbatch` (list `design/jobs_noshift.txt`) -> `results_noshift/`, `results_noshift_Ton20000/`.
5. Summary: `python scripts/summarize_fig5.py` -> `results_summary/fig5_per_rep.tsv.gz`, `results_summary/fig5_cells.tsv` (sweeps per replicate, soft share, origin fractions, matched no-shift baseline and excess with 2,000 bootstrap resamples, seed 20261210). Gradual (`_grad`) and smoke-test runs are excluded.

Resources: 1 CPU, 24-48 GB, up to 7 days per task (several tasks were resubmitted with more memory or time; settings and seeds unchanged).

## Outputs used by figure scripts
- `results_summary/fig5_cells.tsv` (fig5_shift.R, S16_slim.R, S17_slim_sensitivity.R).
- `results_summary/fig5_demography_epochs.tsv` (fig5_shift.R, panel A): epochs and diploid sizes of each bottleneck setting, read from the run records (FSC haploid N / 2). The script that wrote this small table was not found; it is a tabulation of the `.par` histories as modified by the bottleneck settings.

## Software
- SLiM 5.2; Python 3.12 with tskit 1.0.3, pyslim 1.1.1, msprime 1.4.4, numpy 2.3.1, pandas 2.3.1 (environment `CH4/tools/slim_origin_env`).

## Not included
- Tier 2 (diPloSHIC on simulated 550-kb blocks), stopped by the user; South rank-2 history comparison; diversity checks; gradual-shift runs; Q = 200 pipeline tests; older summary and plotting scripts.
