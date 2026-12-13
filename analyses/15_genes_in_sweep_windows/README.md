# 15. Genes in sweep windows

Purpose: list annotated genes in the reported diPloSHIC sweep windows, assign them to GO-defined trait categories, test functional enrichment with native g:Profiler g:SCS, and prepare data for featured loci (core SNP allele frequencies, EHH, regional statistics).

Manuscript items: Fig 6A-E, S21 Fig A, S18 Table, S19 Table, S4 Data, S5 Data (Methods "Genes in sweep windows"; S1 Text Methods S6).

Sweep windows throughout: 50-kb diPloSHIC targets with >= 200 within-group segregating SNPs and >= 30% callable, P(hard)+P(soft) >= 0.9, typed by the 3-fold rule (`CH4/selection_scans/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv`, from the sweep-calling analysis).

## Inputs from other analyses
- IM62 v3.1 annotation (Phytozome release 797: gene GFF3, annotation_info, primary proteins) under `/gpfs/gibbs/project/coughlan/shared/genomes/ref/annotations/`.
- diPloSHIC empirical predictions (registry of the six frozen classifiers), sweep calls (H6 table above).
- Window statistics: `window_stats_25kb_callable30_20261108` (FST, dxy, pi, Tajima's D, GEA WZA), `pbs_moments_joint_trios_20261119/inputs/empirical_pbs.tsv.gz`, `sweep_window_stat_enrichment_20261205` (XP-EHH), `sweepfinder2_six_groups_20261026` (CLR), `haplosweep_empirical_typing_20261126` (HaploSweep WZA).
- Matched pair-only phases and original genotypes of each pair: `relate_north_current_windows_20261107/inputs/` and `relate_coast_south_extension_20261110/{coast,south}/inputs/`.
- GO ontology `go-basic.obo` (release 2026-07-26) and the TAIR GO annotation file (`tair.gaf.gz`, generated 2026-05-21), downloaded.

## Steps (run order)
### A. Gene annotation and window overlap (`gene_annotation/`; original `CH4/selection_scans/sweep_gene_functional_annotation_20261111/software/`)
1. `python annotate_sweeps.py` -> `results/genome_gene_annotations.tsv` (all 25,113 genes with Arabidopsis best hit, GO, Pfam, Panther, KO, KOG, EC), `results/eligible_window_gene_overlaps.tsv` (every gene x eligible 50-kb target x group; positive overlap of the gene body).

### B. Enrichment, native g:Profiler g:SCS (`gprofiler_gSCS/`; original `.../sweep_gene_functional_annotation_20261111/gprofiler_gSCS/software/`)
2. `run.py` is the shared module (g:Profiler REST API `https://biit.cs.ut.ee/gprofiler/api/gost/`, custom GMT upload, g:SCS and FDR profiles, count checks); it is imported by step 3.
3. `python run_current_rules.py`: per group, foregrounds = genes in sweep windows (all, hard, soft, ambiguous; sets < 5 genes skipped), background = genes in the group's kept targets; per-source GMTs (GO BP/MF/CC, KEGG, KO, KOG, Panther, Pfam, EC) restricted to the background, terms with >= 5 background genes, plus a universal background term so g:SCS uses the custom background -> `results/current_rules_significant_gSCS.tsv`.
4. `python finalize_current_rules.py` -> `results/current_rules_significant_readable.tsv` (term names, number of distinct sweep windows).

### C. Sweep-window genes, trait categories and featured loci (`sweep_window_genes/`; original `CH4/selection_scans/candidate_genes_current_rules_20261205/software/`)
5. `python candidates.py` -> `results/candidate_genes_current_windows.tsv` (one row per gene and group window, with window signals and functions), `results/sweep_windows_signal_summary.tsv`.
6. `python prep_candidate_panels.py` -> `data/candidates_meta.tsv` (18 hand-picked loci; read by step 10).
7. `python prep_atlas_v2.py` -> `data_v2/pages.tsv` and `data_v2/pNN_{tracks,refs,genes,freq,ehh}.tsv` (core SNP: >= 80% called in both groups, >= 2 copies of each allele in the focal group, largest focal-minus-sister frequency difference, gene body first; EHH of both core alleles in the focal group to 300 kb, physical distance).
8. `python patch_xpehh_windows.py`, then `python patch_clr_windows.py`: replace the XP-EHH and CLR tracks in `data_v2/` (final versions).
9. `python go_categories.py` -> `go_categories/sweep_genes_by_GO_category.tsv`, `GO_category_counts.tsv`, `category_definitions.tsv` (release GO plus TAIR GO of the best hit, NOT/ND excluded, is_a/part_of descendants of fixed GO IDs).
10. `Rscript plot_function_map_v2.R` -> `go_categories/function_map_gene_key_derived.tsv` (label numbers of category genes used in Fig 6A and S4 Data; the figure it draws is redrawn by `fig6_panels.R`).
11. `python shared_genes.py` -> `results/shared_genes_six_groups.tsv` (focal-enriched core allele frequency in all six groups from original calls; Fig 6C).
12. `python summary_counts.py` -> `results/sweep_window_gene_category_summary.tsv` (S18 Table).

### D. HSFA6b-like locus, S21 Fig A (`featured_locus_S20A/`)
13. `python haplotype_tables_prepare.py setup` then `... case <id>` (original `CH4/selection_scans/climate_candidate_haplotype_tables_20261111/software/prepare.py`): core SNP and EHH per candidate gene -> `cases/006_Migut.04G034600/EHH_decay.tsv`.
14. `python map_core.py <gene>` and `python prepare_group_pies.py` (original `CH4/selection_scans/climate_candidate_gene_figures_20261111/software/`): core allele frequency in the six groups from original calls (DP >= 3, QUAL >= 30) -> `results/six_group_allele_frequencies.tsv`.
S21 Fig A also uses the regional tracks of page 3 in `data_v2/`.

## Outputs used by figure and table scripts
- fig6_genes.R / fig6_panels.R: `shared_genes_six_groups.tsv`, `data_v2/*`, `current_rules_significant_readable.tsv`, `sweep_genes_by_GO_category.tsv`.
- tab_S18_genes.R (S18 Table, S4 Data): `sweep_window_gene_category_summary.tsv`, `candidate_genes_current_windows.tsv`, `go_categories/*`, `genome_gene_annotations.tsv`, `go-basic.obo`, `tair.gaf.gz`.
- tab_S19_gscs.R (S19 Table, S5 Data): `current_rules_significant_readable.tsv`, `current_rules_significant_gSCS.tsv`.
- S20_loci_introgression.R: `data_v2/p03_tracks.tsv`, `genome_gene_annotations.tsv`, `six_group_allele_frequencies.tsv`, `EHH_decay.tsv`.

## Software
Python 3 (numpy, scipy; diPloSHIC environment `CH4/tools/diploshic_env` for step 5), cyvcf2 (step 14), R 4.4.1; native g:Profiler web service (g:SCS), queried December 2026 (server versions are stored in the raw responses).

## Not resolved
- The script that built the base per-source GMT files and `design/source_manifest.json` read by `run.py` (in `gprofiler_gSCS/inputs/`) was not found.
- The script that wrote `gprofiler_gSCS/results/pfam_names_current_rules.tsv` (Pfam names from the InterPro API, read by step 4) was not found.
- Step 13 reads a 20-gene candidate list (`sweep_gene_functional_annotation_20261111/results/expanded_climate_candidates_background_context.tsv`) whose producing script was not found. `map_core.py` also expects per-gene map inputs written by earlier gene-figure scripts that are not included (only the six-group frequencies are used in the manuscript).

## Not included
Earlier local BH enrichment and circular-shift checks, older candidate figures and atlases, score >= 0.7 candidate lists, and plotting scripts whose figures are redrawn in the manuscript figure scripts.
