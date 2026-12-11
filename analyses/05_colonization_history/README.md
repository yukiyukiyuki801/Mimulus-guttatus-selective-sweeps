# 05 Colonization history

Purpose: reconstruct how the lineages of *M. guttatus* spread across their range, using lineage niche models, Herodotools evoregions, a dated lineage tree, BioGeoBEARS ancestral ranges and TreeMix.

Manuscript items: Fig 1D; S4 Fig; S5 Fig; S3 Table; S4 Table; S1 Text (Methods S1, colonization). Figure and table scripts: `figures_and_tables/scripts/fig1_overview.R`, `S4_herodotools.R`, `S5_biogeobears_treemix.R`, `biogeo_helpers.R`, `tab_S3-S4_biogeography.R`.

All paths in the scripts are absolute paths on the Yale McCleary cluster (project root `/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4`, written `CH4` below). Run scripts from `CH4`.

## Inputs

- IQ-TREE fourfold tree with Porch and sample metadata (from `03_sample_classification_and_structure`).
- Fourfold, LD-pruned SNP VCF with Porch, `inputs_4fold_ldpruned/vcfs/guttatus.filtered.4fold.qc.ldpruned.plusPorch.vcf.gz` (from `01_variant_calling_and_site_filtering`).
- Sample coordinates (`metadata/939_with_population_names_with_adaptive_5_zone.reclassified.corrected_guttatus662.csv`).
- WorldClim 1.4 bioclimatic layers, 5 arc-min (downloaded by `02_enm/63_...sh`).
- Hutchinson BAMs and all-sites VCF, IM62 v3 reference and annotation, and Porch BAM (dated tree).

## Steps (run order)

### 01_lineages
1. `Rscript 01_lineages/73_assign_iqtree_herodotools_lineages.R` – assigns samples to the 23 lineages (nodes of the IQ-TREE tree).
2. `Rscript 01_lineages/75_prepare_herodotools_inputs.R` – writes the 23-tip lineage tree (`herodotools/lineage_tree_23tip_grafen_topology_lengths.tre`).

### 02_enm (MaxEnt niche models)
1. `bash 02_enm/63_download_enm_worldclim_layers.sh`
2. `sbatch 02_enm/60_select_enm_bioclim_variables.sbatch` (runs `60_select_enm_bioclim_variables.R`; |rho| < 0.7 gives BIO5, BIO6, BIO8, BIO12, BIO15, BIO18).
3. `Rscript 02_enm/84_prepare_lineage_enm_occurrences_no_thin.R` (lineages with >= 7 records; 18 lineages).
4. `sbatch 02_enm/97_run_lineage_enm_no_thin_current_array_maxent.sbatch` (array 1-18; runs `64_run_enm_sdm_models.R`; MaxEnt, 10,000 background points, seed 20260525).
5. `sbatch 02_enm/102_*.sbatch` (runs `101_threshold_existing_lineage_enm_maxent.R`; maximum sensitivity + specificity threshold).
6. `sbatch 02_enm/99_*.sbatch` (runs `98_collect_lineage_enm_maxent_outputs.sh`).

### 03_herodotools
1. `sbatch 03_herodotools/106_run_herodotools_from_lineage_enm_maxent_0d5deg.sbatch` (runs `86_run_herodotools_from_lineage_enm_current.R`; 0.5-degree grid, K = 1-12 evoregions by k-means, seed 20260604; K = 4 used).
2. `sbatch 03_herodotools/108_run_biogeobears_lineage_enm_grid0d5.sbatch` (runs `108_...R`). Only its lineage-by-evoregion occupation table is used (input to BioGeoBEARS region coding); the model fit in this script is not used.
3. `Rscript 03_herodotools/111_make_complete_dispersal_source_panels.R` – dispersal-source table for S4 Fig F.

### dated_tree (500-gene MCMCtree dating; S5 Fig A, S4 Table)
1. `01_gene_selection_and_calls/`: `714_prepare_all_single_copy_genes.py` (single-copy genes across the reference genomes) and `878_porch_orthology_starbeast_pipeline.py` (Porch orthology and the eligible gene pool; its StarBEAST chains are not used). `700_*.sbatch`/`701_*.py`, `716_*.py` and `717_*.sbatch` call and export coverage-masked full CDS per sample.
2. `02_alignment_topology/932_fixed_topology_calibrated_phylogeny.py` – controller, run as `python 932_fixed_topology_calibrated_phylogeny.py prepare`; it submits the included `.sbatch` stages (fourfold topology audit, IQ-TREE topology, full-gene calls, transpose, `718_full_gene_alignment.py` alignment, selection of 500 genes). Its BEAST XML/chain stages are not used.
3. `03_iqtree_mcmctree/workflow.py prepare` then `workflow.py monitor` – IQ-TREE ML on 135 samples (two codon partitions, GTR+F+G4, fixed topology), Hessian for 134 ingroup samples, and MCMCtree (3 prior + 3 posterior chains; clock 2; soft calibrations at the guttatus root 0.674 Ma and the tilingii/minor/caespitosa MRCA 0.382 Ma). `collect.py` summarizes chains; `plot_dated_tree.R --clades-only` writes the 25-lineage dated tree used downstream.

### 04_biogeobears (S5 Fig A-B, S4 Table)
1. `python 04_biogeobears/900_prepare_biogeobears_four_evoregions.py` – tip region coding from the four evoregions.
2. `python 04_biogeobears/20261108_prepare_biogeobears22.py` – prunes the dated tree to 22 lineages and writes inputs.
3. `python 04_biogeobears/software/controller.py start` then `controller.py monitor` – 6 models (DEC, DIVALIKE, BAYAREALIKE, each +/- J) x 3 starts x maximum range size 1 and 2 (`worker.sbatch` -> `fit_wrapper.R` -> `fit.R`; `906_max1_cladogenesis_reference_kernel.R` gives the range-size-1 cladogenesis matrix). `finish.py` runs `summarize_plot.R` and `bsm.R` (100 stochastic maps).

### 05_treemix (S5 Fig C)
1. `sbatch 05_treemix/160_*.sbatch` (runs `159_make_treemix_23lineages_plusporch_input.py`; 23 lineages + Porch, sites called in all populations).
2. `sbatch 05_treemix/161_*.sbatch` – m = 0, 10 runs (`-root Porch -global -se -k` random, seeded).
3. The m = 0 tree of replicate 6 (k = 96) was copied by hand to `metadata/fixed_m0_topology_from_unconstrained_rep6_k96.tree` (no script).
4. `sbatch 05_treemix/162_*.sbatch` – fixed m = 0 tree, m = 1-15, 10 runs each; `180`/`181` rerun failed runs.
5. `sbatch 05_treemix/186_*.sbatch` (runs `185_*.py` and `187_*.R`; variance explained and OptM Evanno delta m).

## Software

R sdm 1.2-59 (MaxEnt), raster/terra; Herodotools 2.0.1; BioGeoBEARS 1.1.3 with optimx 2023-10.21; TreeMix 1.13; OptM (R); IQ-TREE 3.1.4 with IQ2MC; MCMCtree from PAML 4.10.8 (iq2mc fork, commit 8daeead6b55523f375d9ac56dcfac38373ef8a2e); BCFtools 1.21; Python 3 with pysam and Biopython; R 4.4 (R-bundle-CRAN/2024.06).

## Outputs used by figure scripts

- `herodotools/lineage_enm_current_maxent_min7_no_thin_grid0d5deg/*_cell_metrics.tsv`, `_cell_by_lineage_presence_absence`, `_evoregion_k_diagnostic`, `_evoregion_assignments_K2_to_K12`, `_dispersal_from_by_source_evoregion_complete_A_to_D.tsv`.
- `enm/sdm_modeling_lineages_no_thin_current_maxent/combined/*_model_evaluation.tsv`.
- `herodotools/biogeobears_22tips_dated_AD_20261108/` model comparison, node ranges and BSM summaries; `phylogeny_dating/iqtree_genes_calibrated_20261107/results/` node ages.
- TreeMix summaries (`treemix_fixed_m0_all_valid_runs.tsv`, `optm_evanno.tsv`, best run per m).

## Notes

- The generated R module file `R_environment.sh` used by the BioGeoBEARS worker is not included (environment file).
- Unused alternatives are not included: earlier BioGeoBEARS runs on the 23-tip Grafen tree, BEAST/StarBEAST dating, and the unconstrained-topology IQ-TREE branch.
