# Structured SLiM histories scored by diPloSHIC

Purpose: simulate neutral, hard-sweep and soft-sweep histories under locally structured, partially selfing models fitted to each focal group, and score them with that group's frozen diPloSHIC classifier.

Manuscript items: Fig 4C, S11 Fig (structured panel through `H7`, folder `08_diploshic`), S16 Fig A sensitivity, S14 Table.

## Model

Each group is a set of locality demes (9-14, matching sampled localities) under its moments size history, connected by migration. Migration multiplier (Mx), onset of structure (Tx) and selfing (0-0.5) were chosen from a grid by fit to empirical pi, thetaW, SFS, LD, FIS and haplotype statistics. Simulations are scaled by Q = 20 and use the discoal training priors for mutation, recombination and s. Each history covers 550 kb with the selected site in the central 50 kb; genotypes are masked like empirical windows and phased with Beagle 5.4 as for the empirical data. 500 families per group (400 library-train, 100 held out), one neutral, hard and soft history each.

Backgrounds (`design_library.py` writes the chosen setting of each group as a `*.frozen.json` config):
- North and South derived (`a_north_der_south_der/`, root `selection_scans/slim_six_groups_GH_structure_Q20_20261117`).
- North, South and Coast ancestral (`b_anc_groups_selfing_fit/`, root `selection_scans/neutral_structure_selfing_fit_20261118`).
- Coast derived, with fixation within 0-100 generations (`c_coast_der/`, root `selection_scans/coast_der_fixage100_200_550kb_20261119`).

## Steps

1. Neutral grid fit: `design.py`, `design_refine.py` (grid cases), `worker.sbatch` -> `worker.py <task>` (`neutral.slim`, `observe.py`, `phase_adapter.py`, `metrics.py`), `summarize.py`, `report_group.py`, `fit_ratio_table.py` (fit score per grid point); `discoal_neutral_metrics.py` gives the discoal comparison. For North/South derived the same steps are in `a_north_der_south_der/` (`worker.py`, `stages.py`, `summarize.py`).
2. Selection libraries: `design_library.py` writes the frozen config; `selection.sbatch` -> `selection_worker.py <index>` runs `selected_prefix.slim` (shared neutral prefix and checkpoints) and `selected_branch.slim` (hard: new mutation; soft: standing variant at f0 up to 0.05; whole-window fixation required) and observes/phases the sample. `continuation/controller.py` (`monitor.sbatch`) released the remaining ancestral and Coast derived families; `a_north_der_south_der/selection_stage.py` and `monitor.py` did this for the derived groups. Coast derived used `c_coast_der/trial.sbatch` -> `selection_worker.py` and `report.py`.
3. Scoring (`d_cnn_scoring/`, root `selection_scans/diploshic_structured_neutral_20261121`): `controller.py prepare|<stage> <i>` with `prepare.py`, `pair_artifact.py`, `analysis.py`: rebuild diPloSHIC observations and 132 features of every history and predict with the group's frozen CNN and training preprocessing -> `results/structured_all_truth_predictions.tsv`.

Commands: `CH4/tools/slim_origin_env/bin/python <script> <task>` (with `module load Java` for Beagle); scoring uses `CH4/tools/diploshic_env/bin/python`.

## Software

SLiM 5.2, msprime 1.4.4, pyslim 1.1.1, tskit 1.0.3, Beagle 5.4 (beagle.29Oct24.c8e.jar), diploSHIC 1.1.0, TensorFlow 2.21.0.

## Not included

Gene-flow grid, H12/G12 Bayes-factor analyses of these libraries, the stopped later expansion of the derived-group selection library (only completed families are used), the 100-kb coordinate-compression benchmark and the 200- and 500-generation Coast derived trials.
