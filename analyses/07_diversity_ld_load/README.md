# 07 Diversity, linkage disequilibrium and genetic load

Purpose: compare the six focal groups in nucleotide diversity, Tajima's D, linkage disequilibrium decay, heterozygosity, runs of homozygosity (ROH) and genetic load, and check the effect of lab-selfed lines and of the outgroup used to polarize alleles.

Manuscript items: Fig 2B-G; S9 Fig; S10 Fig; S8 Table. Figure and table scripts: `figures_and_tables/scripts/fig2_six_groups.R`, `six_group_tests.py`, `S8_selfing_sensitivity.R`, `S9_polarization.R`, `tab_S8_diversity.R`. Fig 1E (population expected heterozygosity) is computed by `figures_and_tables/scripts/pop_he_pseudohaploid_pop55.py`.

All paths are absolute paths on the Yale McCleary cluster (project root `/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4`, written `CH4`).

## Inputs

- Hutchinson all-sites VCF (943 samples, explicit invariant sites) and the six-group SNPable plus failed-variant mask; six-group variant VCFs per chromosome (`smcpp_runs/smcpp_six_focal_variant_mask/vcf/by_chr/`) (from `01_variant_calling_and_site_filtering`).
- Six focal-group sample lists and popmap (`selection_scans/six_focal_groups/samples/`) (from `03_sample_classification_and_structure`).
- Porch all-sites VCF (`allIndv_PlusPorch_rename.allSites.vcf.gz`), IM62 v3.1 annotation and UniRef100 (genetic load).
- Relate pair inputs with Porch polarization (from `02_phasing_and_polarization`) for the polarization check.
- Sample cross-type sheet (`samples_hutchinson.xlsx`, not included).

## Steps

### 01_diversity_25kb (Fig 2C-D, S8 Table)
`controller.py launch` runs `calculate.py` per chromosome (stage `chrom`) and `controller.py report` runs `report.py`. Unmodified pixy 2.2.4 (tag commit d268837c2e9bf4095c39e274a1dfa1deb0a31cf1) functions compute pi, Watterson's theta, Tajima's D, Hudson FST and dxy in 25-kb windows from observed variant and invariant genotypes (DP >= 3, complete diploid genotypes); windows need >= 30% callable sequence. `validate_estimators.py` checks the estimators against hand calculations. `gea.py` and `author_WZA.py` are the GEA stage of the same pipeline (WZA in 25-kb windows from existing BayPass scores), used by the climate analyses. Output: `results/group_stats_25kb.tsv.gz`.

### 02_ld_decay (Fig 2B)
1. `287_make_ld_snpable_filtered_vcfs_by_chr.sbatch` – removes masked sites from the per-chromosome VCFs.
2. `288_run_ld_decay_six_focal_snpable_filtered_by_chr.sbatch` – PopLDdecay per group and chromosome (MAF 0.05).
3. `289_summarize_ld_decay_six_focal_snpable_filtered.sbatch` – runs `280_summarize_ld_decay_six_focal.R` (`summary/six_focal_poplddecay_by_chr.tsv`).
4. `python ld_decay_bins.py` (run in `selection_scans/ld_decay_figure_20261124`) – mean r^2 in 500-bp bins and the distances of 50% and 90% decay (`results/LD_decay_500bp_bins.tsv`, `LD_decay_distances.tsv`).

### 03_roh_heterozygosity_selfing (Fig 2E-F, S9 Fig)
1. `crosstype_audit.py` – cross type (outcrossed, field, G1, G2+ selfed) of each sample (`six_group_sample_crosstype.tsv`). `heterozygosity.sbatch` (runs `heterozygosity.py`) – per-sample heterozygosity on Chr_01.
2. `542_run_roh_six_focal_snpable_maf05_missing20.sbatch` – PLINK ROH (F_MISSING < 0.2, MAF >= 0.05; `--homozyg-snp 50 --homozyg-density 50 --homozyg-gap 1000 --homozyg-window-snp 50 --homozyg-window-het 1 --homozyg-window-missing 5 --homozyg-window-threshold 0.05`; minimum 100, 300 and 500 kb), then `Rscript 543_summarize_plot_roh_six_focal.R`.
3. `python 01_sample_sets.py` – subsets without G2+ lines, outcrossed/field only, and 100 same-size random subsets (seed 20261204).
4. `sbatch 02_diversity_subsets.sbatch` (runs `02_diversity_subsets.py`, which imports `01_diversity_25kb/calculate.py`) – diversity for each subset.
5. `sbatch 03_roh_subset_rerun.sbatch` – ROH with MAF recomputed within subsets.
6. `python 05_summarize_diversity.py`, then `python 04_summarize_roh_het.py`, then `Rscript roh_length_bins_by_subset.R`. Outputs: `results/diversity_group_set_summary.tsv`, `roh_het_per_individual.tsv`, `roh_length_bins_by_subset.tsv`.

### 04_genetic_load (Fig 2G)
1. `334_download_build_uniref100_sift_db.sbatch` – UniRef100 SIFT database.
2. `339_run_sift4g_genetic_load_six_focal.sbatch` (runs `336_make_sift_substitutions_from_vcf.py`) – coding substitutions and the Porch outgroup VCF per chromosome.
3. `345_run_sift4g_all_refalt_by_chr.sbatch` (runs `344_make_all_refalt_sift4g_inputs.py` and SIFT4G), then `346_collect_sift4g_all_refalt_annotations.sbatch` (runs `347_collect_refalt_sift_predictions.py`).
4. `350_run_estsfs_six_focal_by_chr_tier.sbatch` (array; runs `348_prepare_estsfs_inputs.py`, est-sfs with one outgroup, model 2, 10 random starts, then `349_collect_estsfs_posteriors.py`).
5. `352_calculate_plot_estsfs_weighted_load.sbatch` – runs `351_calculate_estsfs_weighted_load.py` (deleterious SIFT <= 0.05; derived counts weighted by est-sfs ancestral probabilities) and `342_plot_sift4g_porch_polarized_load.R`. Output: `tables/six_focal.snpable_masked.sift4g_refalt_estsfs_weighted.per_individual_load_ratios.tsv`.

### 05_polarization_check (S10 Fig)
1. `sbatch p1.sbatch` (runs `p1_porch_vs_tilingii_polarization.py` per pair and chromosome), then `python p1_summary.py` – agreement of Porch and *M. tilingii* ancestral states.
2. `sbatch p2_estsfs.sbatch` (runs `p2_estsfs_prepare.py` and est-sfs with Porch only and with *M. tilingii* plus Porch), then `python p2_compare.py`. Outputs: `results/P1_porch_vs_tilingii_polarization.tsv`, `P2_estsfs_polarity_comparison.tsv` in `selection_scans/hardsoft_colonization_hypotheses_20261112`.

## Software

pixy 2.2.4; PopLDdecay 3.43; PLINK 1.9b_6.21; BCFtools 1.21 (1.11 in step 04-2); SIFT4G (commit 8fd9f4042723f017afa1624400e1bf6a80abd0d1) with UniRef100; est-sfs 2.04 (GSL 2.8); Python 3 with numpy, pandas and pysam; R 4.4 (R-bundle-CRAN/2024.06) with ggplot2.

## Notes

- Not included: the pixy source (third-party; cite pixy 2.2.4), the pipeline's own `plot.R` figures (not in the paper) and earlier 100-kb window statistics.
