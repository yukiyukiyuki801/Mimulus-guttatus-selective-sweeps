# 03. Sample classification and population structure

Purpose: assign the 939 sequenced plants to taxa, remove non-*guttatus*, unstable and contaminated plants, describe structure of the 662 retained *M. guttatus* (PCA, fastmixture, TESS3, SNP tree), define the three clades, 23 lineage units and six focal groups, and build the 55 merged populations.

Manuscript items: Fig 1A and 1C; S1 Fig (A-E); S2 Fig; S1, S2 (sample sets) and S5 Tables; S1 Data. Methods "Sample classification and population structure"; S1 Text Methods S1.

## Inputs
- Lab filtered all-sites VCF and fourfold SNP VCF (folder 01); multi-species VCF with Porch and reference species (lab file, folder 01).
- Sample metadata `939_with_population_names_with_adaptive_5_zone.csv` (coordinates, PopCode, field species ID; in `salinity_scratch_archive_20260712/redo_new_vcf_939/`); sample sheet `samples_hutchinson.xlsx` (cross types).

## Steps (run order)
### A. Species assignment (`species_assignment/`; S1 Fig A-C)
Workspace: `salinity_scratch_archive_20260712/redo_new_vcf_939/` (archived copy of the original scratch run; scripts resolve paths relative to it).
1. `subset_merge_northern_decorus_8samples.sbatch`: adds 8 northern *M. decorus* (from the multi-species VCF) to the 931-plant overlap-site VCF `overlap_samples_sites.max20missing.vcf.gz` -> `merged_overlap_plus_northern_decorus_8samples.vcf.gz` (939 plants). The script that built the overlap-site VCF (sites with <= 20% missing genotypes shared with the reference species) was run in scratch and is not preserved.
2. `salinity_pca_checks.sbatch` (runs `salinity_pca_checks.py`): plink2 PCA of all 939 plants and the PopCode ancestry-spread rule (unit mean distance to centroid > mean + 1 SD; keep the plant closest to the centroid) -> `pca_salinity/salinity_overlap_max20missing.plink.eigenvec/.eigenval`, `.step3_popcode_variation.tsv`.
3. `salinity_fastmixture.sbatch` -> submits `salinity_fastmixture_array.sbatch` (7 geographic zones; each zone = 173 reference plants + unassigned plants of that zone; MAF >= 0.01; fastmixture K = 2-12, `--cv 5`, seed 42); uses `plot_fastmixture_results.py`, `summarize_fastmixture_cv.py`.
4. `classify_and_plot_redo.sbatch`: `plot_fastmixture_k12_consistent.py` (aligns K = 12 components to species labels; writes `fastmixture_salinity/k12_consistent_species_colors/<zone>.K12.component_mapping.tsv`), `classify_tbd_with_new_rules.py` (> 0.40 on a species' dominant component; >= 0.80 profile similarity for southern *M. decorus*; PCA nearest-reference rule), `make_reclassified_annotation_csv.py` -> `939_with_population_names_with_adaptive_5_zone.reclassified.csv` (column `final_classification`). The other plotting calls in this wrapper make exploratory PDFs only (scripts not included).

### B. Shared fourfold SNP panel and fastmixture (`snp_panel_and_fastmixture/`; S1 Fig D)
5. `01_make_shared_4fold_ldpruned_inputs.sbatch`: 667 *guttatus* plants, lab fourfold SNP positions, VCFtools biallelic, MAF >= 0.01, QUAL >= 30, minDP 3, mean DP 5-20; PLINK 2 `--indep-pairwise 50 5 0.2`; also extracts Porch at the same sites and merges it for IQ-TREE. Outputs under `inputs_4fold_ldpruned/`.
6. `04_fastmixture_prepare_and_submit.sbatch`: PLINK bed `fastmixture_shared_snps/guttatus_4fold_ldpruned_667` (this bed is the input for PCA, fastmixture, TESS3 and FEEMS). It also auto-submits an earlier one-seed fastmixture run (scripts 05/06, not used and not included).
7. `07_run_fastmixture_10rep_k2_15_array.sbatch` (array 1-140: K = 2-15 x seeds 101...1001, `--cv 5`) -> `fastmixture_shared_snps_10rep/`; `08_summarize_fastmixture_10rep_best_by_k.sbatch` (runs `summarize_fastmixture_best_replicates.py`) -> `guttatus_4fold_ldpruned_667.10rep.all_replicates.tsv`, `.best_by_k.tsv`.
8. `48_plot_fastmixture_best_by_k_iqtree_clades.R`: aligns components across K and writes `fastmixture_shared_snps_10rep/plots_iqtree_clade_order/fastmixture_best_by_k_plot_data.tsv` (K = 3 colours used by TESS3 alignment). Needs step C.

### C. SNP tree, clades, contaminants, lineages and focal groups (`iqtree_clades_and_groups/`; Fig 1A, S2 Fig, S5 Table)
9. `02_run_iqtree_plus_porch.sbatch`: vcf2phylip 2.9 (`-m 0 -n -f`), IQ-TREE 2.1.2 `-m TVM+F+I+R9 -bb 1000 -o Porch`; Porch-rooted copies written with Biopython.
10. `17_assign_iqtree_topology_clades.R` -> `iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv` and `iqtree_porch_topology_clade_assignments.tsv`.
11. `69_plot_iqtree_three_clade_coastal.R`: adds `iqtree_three_clade` (Coast = MRCA clade of TP and SBC) to both tables (also draws a map).
12. `70_mark_iqtree_contamination_samples.R`: marks the five tree-placement contaminants (035-1, 231-2, 106-1, 245-1, 259-1) and writes `iqtree_suspected_contamination_samples.tsv`.
13. `71_prune_iqtree_remove_contamination.R` -> `guttatus_4fold_ldpruned_plusPorch.rooted_porch.remove5_contamination.contree` (662 + Porch).
14. `72_plot_iqtree_nodes_for_lineage_picking.R` (node-number plot used to choose lineage nodes), `73_assign_iqtree_herodotools_lineages.R` (23 lineage nodes) -> `clade_annotation/herodotools_lineages/iqtree_herodotools_sample_lineage_annotation.tsv`, `iqtree_herodotools_lineage_summary.tsv`.
15. `261_plot_full_iqtree_all_node_numbers_for_selection.R` (node-number plot used to choose focal-group nodes); `264_plot_final_anc_der_group_maps.R` (nodes 672, 968, 997, 1057, 1145 without SCH, 1194) -> `selection_full_tree_nodes/final_ancestral_derived_group_maps/final_ancestral_derived_group_descendant_samples.tsv`; `275_prepare_six_focal_smcpp_ld_samples.sh` -> `selection_scans/six_focal_groups/samples/final_six_focal_groups.popmap.tsv` and per-group sample lists (131 plants).

### D. PCA of the 662 plants (`pca/`; Fig 1C)
16. `03_run_pca_shared_snps.sbatch`: writes the five-contaminant remove list `pca_shared_snps/remove5_plink_ids.tsv` (its older 667-sample PCA is not used).
17. Final PCA (run interactively in `paper_figures_plosbio_20261204/pca/`, PLINK v2.00a3.7, commands from the logs):
    `plink2 --bfile fastmixture_shared_snps/guttatus_4fold_ldpruned_667 --allow-extra-chr --remove remove5.txt --freq --pca 10 --threads 4 --out guttatus_662_4fold_ldpruned`
    `plink2 --bfile fastmixture_shared_snps/guttatus_4fold_ldpruned_667 --allow-extra-chr --remove remove5.txt --make-rel square --threads 4 --out grm` (GRM trace written to `grm_trace.txt` for percent variance).
18. `pca_and_style_preview.R` -> `pca/pca_662_with_groups.tsv` (adds clades and focal groups; also a preview plot).

### E. TESS3 at K = 3 (`tess3/`; Fig 1A strip, S1 Fig E)
Root `population_structure/tess3_k3_fastmixture_comparison_20261108/`. `prepare.py` (662 plants, LD-pruned fourfold SNPs, coordinates, fastmixture K = 3 Q from the 10-replicate run, colour alignment) -> `controller.py launch` runs `fit.R` 10 times (tess3r 1.1.0, commit 1e333c2b8d6fdb59e52996d18276ee6ee1ab25a4; K = 3, projected least squares, lambda = 1, tol 1e-5, max 200 iterations, seeds 2026110801-2026110810; Albers projection) -> `controller.py report` (`report.py`, `extract_native_metrics.R`, `plot.R`, `map_panel_alignment.R`). Best start = lowest RMSE. Outputs `results/TESS3_K3_individual_ancestry_aligned.tsv`, `TESS3_fastmixture_Q_difference.tsv`, `TESS3_K3_descriptive_surface_grid.tsv`. `resource_helpers.py` handles Slurm submission/retries.

### F. Merged populations and cross types (`populations_and_cross_types/`; S1 Table, S5 Table, S1 Data, S13 Fig)
19. `190_make_cladeaware_max20_diversity_inputs.py`: merges sites of the same clade within 50 km, 4-20 plants -> `population_diversity_662_corrected_4fold/merged50km_cladeaware_max20_min4.{sample,population}_metadata.tsv` (55 populations, 559 plants).
20. `crosstype_audit.py`: cross type per plant from `samples_hutchinson.xlsx` plus user-supplied updates -> `selection_scans/sample_crosstype_audit_20261203/results/{all662,six_group}_sample_crosstype.tsv`.

## Software
PLINK 2 (v2.00a3.7, 24 Oct 2022), VCFtools, BCFtools, fastmixture 1.3.0, IQ-TREE 2.1.2, vcf2phylip 2.9, tess3r 1.1.0, R (ape, ggplot2, readr), Python 3 (pandas, Biopython).

## Outputs used by figure/table scripts
`salinity_scratch_archive_20260712/redo_new_vcf_939/{pca_salinity,fastmixture_salinity}/*`; `fastmixture_shared_snps_10rep/*.all_replicates.tsv`; `iqtree_plus_porch/*.remove5_contamination.contree` and `clade_annotation/*`; `selection_scans/six_focal_groups/samples/final_six_focal_groups.popmap.tsv`; `paper_figures_plosbio_20261204/pca/*`; TESS3 results; merged-population metadata; cross-type tables.
