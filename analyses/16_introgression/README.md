# 16. Introgression from *Mimulus nasutus*

Purpose: test for gene flow between *M. guttatus* clades/groups and other species of the complex (Dsuite D/f-branch), find 50-kb windows with excess allele sharing (fdM), test their overlap with sweep windows, and characterize *M. nasutus* ancestry in South *guttatus* (local genealogies, individual f4-ratio, Ancestry_HMM dating, FST and IBD).

Manuscript items: Fig 7, S21 Fig B-D, S22 Fig, S20 Table, S6 Data, S7 Data (Methods "Introgression from *Mimulus nasutus*"; S1 Text Methods S7).

Original locations: `CH4/selection_scans/species_level_introgression_20261113/` (folders 01-06) and `CH4/selection_scans/ibd_fst_species_20261204/` (folder 07).

## Inputs
- Hutchinson unfiltered all-sites VCF `CH4/smcpp_runs/smcpp_final/vcf/hutchinson_unfiltered.vcf.gz` (662 *guttatus* and other species) and the Coughlan-lab multi-species all-sites VCF (`allIndv_PlusPorch_rename.allSites.vcf.gz`, including the Porch outgroup).
- SNPable k80 mask `CH4/smcpp_runs/smcpp_final/mask/Mimulus_guttatus_var_IM62_v3.snpable_k80.missing.sorted.merged.bed.gz`.
- Clade/group membership: `iqtree_three_clade` labels and `CH4/selection_scans/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv`; sample metadata `CH4/metadata/939_with_population_names_with_adaptive_5_zone.reclassified.corrected_guttatus662.csv`.
- Sweep windows `hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv` and gene annotation `sweep_gene_functional_annotation_20261111/results/genome_gene_annotations.tsv` (analysis 15).
- South fastsimcoal2 SC_N3 sizes (Relate N, Ancestry_HMM Ne).
- `config/`: taxon tree and SETS files for Dsuite, window sizes and trios for Dinvestigate, sample tables, 1-Mb chunk list, chromosome lengths, IBD sample list and accessible-region BED.

## Steps (run order)
### 01 Samples (`01_samples/`)
1. `python s1_samples.py`: sample table (original species identifications and published lineages only; anomalies, *M. nudatus* and *M. pardalis* excluded).
2. `sbatch p1_placement.sbatch`, `python p2_placement.py`: tree placement of extra lab samples; failures dropped.
3. `python s2_popfiles.py`, `python d0_sets.py` -> `design/*` and Dsuite SETS files (in `config/`).

### 02 Merged informative-site VCFs (`02_merge_vcf/`)
4. `sbatch s4_array.sbatch` (one task per 1-Mb chunk in `config/design/chunks.tsv`; runs `s4_chunk.py`, which calls `s3_extract_counts.sh`): SNPable mask, DP < 3 to missing, biallelic SNP/invariant records, taxon call rates, Porch homozygous -> `work/chunks/<chunk>.npz`.
5. `sbatch d1_array.sbatch` (runs `d1_chunk_vcf.sh`), then `sbatch d2_concat.sbatch` -> `dsuite/vcf/Chr_XX.vcf.gz` (Hutchinson and lab calls merged at the passing sites).

### 03 Genome-wide D and f-branch (`03_dsuite_genomewide/`)
6. `sbatch d3_dtrios.sbatch`: Dsuite Dtrios -k 20 with the taxon tree per chromosome (tasks 1-14), plus a batch-control set (same 71 individuals called in both pipelines, tasks 15-28).
7. `bash d4_combine_fbranch.sh`: DtriosCombine, Fbranch at p < 0.01 (primary) and Bonferroni 0.000227 -> `dsuite/out/main/fbranch_p0.01.txt`, `fbranch_p0.000227.txt`.
8. `python s7_gate.py` -> `results/genomewide_gate.tsv` (trios tested in windows: f-branch > 0.1).
9. Chr 13 inversion and fourfold-site checks (S1 Text): `sbatch d10_chr13_inversion.sbatch`, `bash d11_chr13_inversion_fbranch.sh`, `sbatch d12_fourfold_dtrios.sbatch`, `bash d13_fourfold_fbranch.sh`, `python s15_chr13_inversion_compare.py`.
`s10_plot_fbranch.R` draws the f-branch matrix; `fig7_introgression.R` sources part of it.

### 04 Window fdM (`04_fdM_windows/`)
10. `sbatch d5_dinvestigate.sbatch`, `d6_dinvestigate_fixedSNP.sbatch`, `d7_dinvestigate_new.sbatch`: native Dsuite Dinvestigate (parity reference).
11. `sbatch --array=1-14 s6d_array.sbatch` and `s6d_new.sbatch` (`s6d_fixed_windows_dsuite.py`): D/fdM in fixed 50-kb windows on the diPloSHIC grid with Dinvestigate's rules (parity checked against native output) -> `dsuite/fixed50kb/*.fixed50kb.tsv.gz`.
12. `python s8_candidates_gated.py` -> `results/selected_window_fdM_fixed50kb.tsv.gz`, `selected_window_trios.tsv`, candidate windows.

### 05 Overlap with sweeps, genealogies and window composites (`05_overlap_and_genealogies/`)
13. `python s25_overlap_tiers.py` -> `results/s25_overlap_windows.tsv` (nasutus-to-South fdM candidates that are also South sweep windows under the reporting rules).
14. `python s32_overlap_null_interval.py` -> `results/s32_overlap_null_interval.tsv` (circular-shift null for the overlap count).
15. `python s26_overlap_window_followup.py` -> `results/s26_overlap_cores.tsv`, `s26_overlap_genes.tsv`, allele frequency by population.
16. `sbatch s27_overlap_genealogy_array.sbatch` (runs `s17_species_local_genealogy.py <chrom> <core>`): Beagle 5.4 phasing of the region, Relate v1.2.4 (mu 1.5e-8, 4 cM/Mb, haploid N 820,430, seed 20261114), tree at the core SNP -> `work/species_genealogy/<k>.tree.newick`, `.tips.tsv`.
17. `python s19_window_composites.py [W9_...,W10_...]` -> `work/composites/<window>.{core.json,tracks.tsv,ehh.tsv,map.tsv,groups.tsv}` (S21 Fig B-D).
`s30_plot_overlap_three_groups.R` is the original overlap-window plot; it reads `results/s30_overlap_genes_with_symbols.tsv`.

### 06 nasutus ancestry, geography and dating (`06_nasutus_ancestry_and_dating/`)
18. `python s21_individual_nasutus_f4ratio.py` -> `results/s21_individual_nasutus_f4ratio.tsv` (per-individual f4-ratio, 1-Mb block jackknife).
19. `python s22_nasutus_allele_map.py` -> `results/s22_nasutus_sites.tsv`; `python s24_f4ratio_geography.py` -> `results/s24_population_nasutus_ancestry.tsv`, `s24_individual_nasutus_ancestry_geography.tsv`.
20. `python s23_ancestry_hmm_inputs.py`, then `bash jobs_ahmm.sh <set> <proportion> <Ne>` and `bash jobs_ahmm_models.sh <set> <proportion> <Ne>` (Ancestry_HMM 1-, 2- and 3-pulse models; proportion from step 18, Ne from South FSC), then `python s28_ahmm_model_comparison.py` -> `results/s28_ahmm_model_comparison.tsv`.

### 07 FST and IBD (`07_fst_ibd/`)
21. `sbatch s1_counts.sbatch` (`s1_group_counts.py`): per-site allele counts per group; `python s2_hudson_fst.py` -> `results/fst_all_pairs.tsv` (Hudson FST, ratio of averages, 1-Mb jackknife SE).
22. `bash s3_ibd_vcf.sh` (856 individuals, missingness <= 10%, MAC >= 2), `bash s4_ibdseq.sh` (IBDseq r1206, defaults); optional sensitivity `s5_beagle_hapibd.sh`, `s5b_hapibd_accessible_map.sh` (hap-IBD on Beagle phases).
23. `bash s6_run.sh` (`s6_ibd_summary.py`, segment lengths clipped to marker-dense 100-kb runs in `config/ibd/accessible_100kb_runs.bed`) -> `results/ibd_ibdseq_group_pair_summary.tsv`, `ibd_ibdseq_nasutus_length_histogram.tsv`.

## Outputs used by figure and table scripts
fig7_introgression.R, S20_loci_introgression.R, S21_introgression_windows.R, tab_S20_introgression.R (S20 Table, S6-S7 Data): `fbranch_p0.01.txt`, `fbranch_p0.000227.txt`, `selected_window_fdM_fixed50kb.tsv.gz`, `s25_overlap_windows.tsv`, `s26_overlap_cores.tsv`, `s30_overlap_genes_with_symbols.tsv`, `s32_overlap_null_interval.tsv`, `s22_nasutus_sites.tsv`, `s24_*`, `s28_ahmm_model_comparison.tsv`, `rndmin_candidates_and_background.tsv` (listed if present), species genealogies, window composites, `fst_all_pairs.tsv`, `ibd_ibdseq_*`.

## Software
BCFtools 1.21; Dsuite v0.5 r58 (commit a547f99) with `utils/dtools.py`; Relate v1.2.4; Beagle 5.4 (29Oct24.c8e); Ancestry_HMM (commit 2e03268, Armadillo 11.4.3); IBDseq r1206; hap-IBD (sensitivity); Python 3.12 (numpy, pandas, cyvcf2; environments `CH4/tools/slim_origin_env` and `CH4/tools/diploshic_env`); R 4.4.1.

## Not resolved
- The script that wrote `results/s30_overlap_genes_with_symbols.tsv` (gene list of the overlap windows with Arabidopsis symbols) was not found.
- The script that wrote `results/rndmin_candidates_and_background.tsv` was not found (`s9_rndmin.py` writes per-trio files only); it is read by tab_S20 only if listed.

## Not included
Earlier Python-only genome-wide statistics (`s5_*`, `s56.sbatch`) and windows (`s6_windows.py`, `s7_specific.py`), superseded; RNDmin per trio (`s9_rndmin.py`); six-group Dsuite runs and the B7 sweep-class comparison (`d8`, `d9`, `s6d_six`, `s14`); early follow-ups and South case studies (`s12`, `s15_south_case_studies.py`); g:Profiler of introgression genes (`s31`); plotting scripts redrawn in the manuscript figure scripts; FST/IBD plots and dxy contrasts not reported (`s2b`, `s7`-`s10` plots). Third-party tools (Dsuite, IBDseq, Beagle, hap-IBD) are cited, not copied.
