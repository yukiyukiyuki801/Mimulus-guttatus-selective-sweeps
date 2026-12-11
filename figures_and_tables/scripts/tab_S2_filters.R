# filtering and site sets per analysis family. Values transcribed from existing method notes / logs
# (read-only); a cell is left blank when no recorded value was found. Sources (also given per row in the Source column):
#   02_population_structure_and_diversity.md; scripts/01_make_shared_4fold_ldpruned_inputs.sbatch; fastmixture_shared_snps/guttatus_4fold_ldpruned_667.bim
#   scripts/02_run_iqtree_plus_porch.sbatch; iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.log; 37_Mimulus_ortholog_calibrated_divergence_plan.md
#   selection_scans/window_stats_25kb_callable30_20261108/results/existing_analysis_filter_inventory.tsv (+ AGENTS.md summary of that run)
#   scripts/288_run_ld_decay_six_focal_snpable_filtered_by_chr.sbatch; selection_scans/ld_decay_figure_20261124/README.md
#   24_roh_six_focal_clades.md; roh_six_focal_snpable_maf05_missing20/tables/six_focal_roh_filter_summary.tsv
#   genetic_load_six_focal/sift4g_all_refalt_uniref100/load_estsfs_weighted/tables/six_focal.snpable_masked.sift4g_refalt_estsfs_weighted.run_summary.tsv
#   47_smcpp_matched_fourfold_demography.md; smcpp_runs/smcpp_hierarchical_subsampled_20261117/README.md (as summarized in AGENTS.md)
#   selection_scans/coast_south_fourfold_demography_20261110/results/variant_invariant_three_pair_summary.tsv (as summarized in AGENTS.md); 14_fastsimcoal2_workflow.md
#   selection_scans/diploshic_single_cnn_s001_20261101/README.md; selection_scans/hardsoft_colonization_hypotheses_20261112 (H6 reporting filter)
#   selection_scans/haplosweep_complete_sweeps_20261122/README.md; selection_scans/haplosweep_empirical_typing_20261126/README.md
#   23_relate_tmrca_sweep_windows.md; selection_scans/relate_coast_south_extension_20261110 (AGENTS.md); 36_CLUES2_allele_trajectory_analysis_plan.md
#   22_gea_baypass_wza_analysis.md; 45_species_level_introgression.md; selection_scans/ibd_fst_species_20261204/README.md
source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
r <- function(Analysis, Samples, Sites, Quality, Missingness, MAF, LD, Mask, N, Window, Software, Source)
  data.frame(Analysis = Analysis, Samples = Samples, `Site set` = Sites, `Depth / quality` = Quality, Missingness = Missingness, MAF = MAF,
             `LD pruning` = LD, `Callability mask` = Mask, `Sites or SNPs` = N, Window = Window, Software = Software, Source = Source, check.names = FALSE)
d <- rbind(
 r("Population structure (PCA, fastmixture, TESS3)", "667 M. guttatus fitted (662 shown after removing 5 contaminants); TESS3 662",
   "Biallelic SNPs at annotated 4-fold sites", "QUAL >= 30; genotype DP >= 3; mean depth 5-20",
   "Source VCF filtered at max 50% missing (m50 in file name)", ">= 0.01", "PLINK --indep-pairwise 50 5 0.2", "None beyond source filters",
   "120,365 SNPs", "Genome-wide", "PLINK2 PCA; fastmixture K = 2-15 (10 seeds); tess3r 1.1.0 (K = 3)",
   "02_population_structure_and_diversity.md; scripts/01_make_shared_4fold_ldpruned_inputs.sbatch"),
 r("Per-sample phylogeny", "667 M. guttatus + Porch (M. glabratus) outgroup", "Same 4-fold LD-pruned SNPs as population structure",
   "As population structure", "As population structure", ">= 0.01", "As population structure", "None beyond source filters",
   "120,381 alignment columns (668 sequences)", "Genome-wide", "IQ-TREE 2.1.2, TVM+F+I+R9, 1,000 ultrafast bootstraps; rooted with Porch",
   "scripts/02_run_iqtree_plus_porch.sbatch; iqtree_plus_porch/*.log"),
 r("Lineage dating", "135 samples (lineage representatives and outgroup taxa)", "500 aligned, trimmed genes (codon positions)",
   "Per-sample CDS calls: MAPQ >= 30, base Q >= 20, DP >= 5, genotype confidence >= 20, DP <= 2.5x median coding depth; heterozygotes need >= 2 reads per allele (IUPAC); indels +/- 5 bp masked",
   "Gene sequence kept if >= 80% usable bases; each species needs >= 1 sequence with <= 20% N per gene; absent individuals coded N", "None", "None",
   "None (uncovered or failed bases coded N per sample)",
   "731,595 bp", "Gene alignments", "IQ-TREE 3.1.4 (two GTR+F+G4 codon partitions) + MCMCtree (IQ2MC), fixed topology, two soft calibrations",
   "37_Mimulus_ortholog_calibrated_divergence_plan.md (dating data and CDS calling steps); phylogeny_dating/iqtree_genes_calibrated_20261107/README.md"),
 r("Diversity, FST, dxy, PBS (25-kb windows)", "131 (six focal groups)", "All observed SNP and invariant genotypes", "Genotype DP < 3 or partial diploid set to missing",
   "Missing kept; per-group / pair observed denominators", "None", "None", "SNPable + failed-variant mask; window kept if >= 30% callable (>= 7,500 bp)",
   "", "25 kb non-overlapping", "pixy 2.2.4 estimator code (pi, theta W, Tajima's D, Hudson FST, dxy); PBS from FST",
   "window_stats_25kb_callable30_20261108/results/existing_analysis_filter_inventory.tsv"),
 r("LD decay", "131 (six focal groups)", "Variant-only SNPs, SNPable-filtered", "Inherited from source VCF", "<= 50% per site (PopLDdecay -Miss 0.50)", ">= 0.05",
   "None", "SNPable + failed-variant mask", "3.02-5.52 M biallelic SNPs per group after filters (sum over 14 chromosomes)", "Pairs up to 300 kb; 500-bp bins", "PopLDdecay 3.43 (-MaxDist 300, -Het 0.88)",
   "scripts/288_run_ld_decay_six_focal_snpable_filtered_by_chr.sbatch; ld_decay_figure_20261124/README.md; SNP counts: selection_scans/ld_decay_six_focal_poplddecay_snpable_filtered/by_chr/*.log (Remain SNP Number)"),
 r("Runs of homozygosity", "131 (six focal groups)", "Genome-wide biallelic SNPs (same source as LD decay)", "Inherited from source VCF", "F_MISSING < 0.20", ">= 0.05", "None",
   "SNPable + failed-variant mask; FROH denominator 146,229,047 callable bp", "3,922,843 SNPs", "ROH >= 100, 300, 500 kb",
   "PLINK 1.9 --homozyg (50 SNPs, density 50 kb/SNP, gap 1,000 kb, window 50 SNPs, 1 het, 5 missing)", "24_roh_six_focal_clades.md; six_focal_roh_filter_summary.tsv"),
 r("Genetic load", "131 (six focal groups)", "Coding variants annotated by SIFT4G (UniRef100); derived state weighted by est-sfs posteriors", "Inherited from source VCF (same SNPable-filtered variant-only VCF as LD decay)",
   "No site missingness filter; >= 2 called alleles for est-sfs; load summed over called genotypes", "None", "None",
   "SNPable mask (primary tier)", "8,405,721 coding sites with est-sfs posterior", "Per individual", "SIFT4G; est-sfs 2.04",
   "genetic_load_six_focal/sift4g_all_refalt_uniref100/load_estsfs_weighted/tables/*run_summary.tsv; scripts/348_prepare_estsfs_inputs.py; scripts/350_run_estsfs_six_focal_by_chr_tier.sbatch; scripts/352_calculate_plot_estsfs_weighted_load.sbatch"),
 r("SMC++ (Ne through time)", "Six focal groups (all members); three clades, 30 representative samples each", "Observed 4-fold sites (variant and invariant), same coordinates as Stairway Plot input",
   "Genotype DP >= 3", "Unobserved sites kept as missing (not invented invariants)", "None (folded)", "None", "Parental 80%-called coordinate panel",
   "2.46-2.97 Mb callable 4-fold sites per focal group; 2.96-2.99 Mb per clade", "Whole chromosomes",
   "SMC++ 1.15.4 (-w 10, 10 knots, penalty 4/5/6 chosen by held-out chromosomes; mu 1.5e-8, 1 year/generation)",
   "47_smcpp_matched_fourfold_demography.md; smcpp_runs/smcpp_hierarchical_subsampled_20261117/README.md"),
 r("fastsimcoal2 split times (three ancestral/derived pairs)", "Pairs: North 18+28, Coast 23+17, South 23+22 diploids", "Explicit callable 4-fold sites (variant and invariant)",
   "SNP QUAL >= 30; genotype DP >= 3", ">= 20 called chromosomes per group; < 20% joint missing", "None (folded 20 x 20 joint SFS)", "None (1-Mb block bootstrap)",
   "Partial diploids set to missing; absent positions never filled as invariant",
   "North 2,985,090; Coast 2,980,204; South 2,973,405 sites", "1-Mb blocks (205 fit / 52 held out; Coast 204 / 52)", "fsc27093 (fastsimcoal2), mu 1.5e-8",
   "selection_scans/coast_south_fourfold_demography_20261110; AGENTS.md summary"),
 r("moments histories for diPloSHIC training", "Each focal group separately", "Genomic-background 550-kb contexts (all sites, not 4-fold only)", "Inherited from source VCF (genotype DP >= 3, SNP QUAL >= 30, mean depth 5-20)",
   ">= 50% called diploids; >= 20 called chromosomes (projected to 20)", "None (folded SFS)", "None", ">= 15% callable in each 50-kb subwindow; invariants from mask",
   "Fit: 80-82 contexts, 16.3-17.3 Mb callable; held out: 48-51 contexts, 9.8-10.9 Mb callable (per group)", "550-kb contexts (train / held-out blocks)",
   "moments 1.6.1 (1-3 epoch single-population models, AIC)", "selection_scans/diploshic_single_cnn_s001_20261101/README.md; callable bp: selection_scans/diploshic_sfs_consistency_20261110/completion.json"),
 r("diPloSHIC sweep classification", "Each focal group (17-28 diploids)", "Biallelic SNPs segregating in the group", "Inherited from source VCF", ">= 50% called diploids per SNP", "None", "None",
   ">= 15% callable in each of 11 x 50-kb subwindows; reporting set: >= 200 segregating SNPs and >= 30% callable per target",
   "", "50-kb target in 550-kb context", "diploSHIC 1.1.0 CNN (TensorFlow 2.21.0; one per group, 132 features)", "selection_scans/diploshic_single_cnn_s001_20261101/README.md (versions); AGENTS.md reporting rule"),
 r("HaploSweep (iHSL / RiHS)", "Each focal group", "Beagle-phased SNPs polarized with Porch homozygous calls", "Inherited from phasing input", "Phased / imputed (Beagle)", ">= 0.05 (native -maf)",
   "None", "SNPable + failed-variant mask; target >= 30% callable", "2.29-4.16 M SNPs with native iHSL scores per group", "Per SNP; WZA over diPloSHIC 50-kb targets",
   "HaploSweep e3f492d (calc: -maf 0.05, -cutoff 0.05, -e 250000, -gap-scale 20000, -max-gap 200000; norm -bin 0.01)",
   "haplosweep_complete_sweeps_20261122/README.md; haplosweep_empirical_typing_20261126/README.md; SNP counts: haplosweep_complete_sweeps_20261122/runs/paper_snp_000[1-6]/completion.json (native_rows)"),
 r("Haplotype phasing", "131 six-group samples phased together; separately each ancestral/derived pair for Relate/CLUES2", "SNPs (SNPable-filtered tier)", "Inherited from source VCF",
   "Missing genotypes imputed (impute = true); original called genotypes preserved", "None", "None", "SNPable + failed-variant mask",
   "131-sample phase: 44,034,202 variant markers (14 chromosomes); pair phases: as Relate row", "Whole chromosomes",
   "Beagle 5.4 (131-sample phase: 1 cM/Mb map; pair phases: 4 cM/Mb)", "05_selection_detection.md; AGENTS.md (Relate extension); marker count: selection_scans/h12_results_collected/h12_h2h1_100kb/snpable_masked/phased/by_chr/*.beagle_phased.log (Study markers)"),
 r("Relate allele ages", "Ancestral/derived pairs (North 46, Coast 40, South 45 diploids)", "Unique biallelic SNVs polarized with Porch", "Inherited from source VCF",
   ">= 50% called diploids in each group", "None", "None", "SNPable + failed-variant mask; Porch callable bases",
   "Whole genome, polarized SNPs: North 6,995,315; Coast 5,557,654; South 8,436,395 (73.9-74.3 Mb callable)", "Whole chromosomes", "Relate v1.2.4 (mu 1.5e-8, 4 cM/Mb, 1 year/generation; 10 coalescence iterations)",
   "23_relate_tmrca_sweep_windows.md; AGENTS.md; counts: relate_north_current_windows_20261107/inputs/Chr_*/completion.json and relate_coast_south_extension_20261110/{coast,south}/inputs/Chr_*/completion.json"),
 r("CLUES2 selection coefficients", "Focal group subtrees from the pair genealogies", "One iSAFE marker per sweep window", "Inherited from Relate input (source VCF filters)",
   ">= 90% called diploids in both groups", "Focal derived frequency >= 0.5; focal minus paired >= 0.20", "None", "As Relate (SNPable + failed-variant mask; Porch callable bases)", "", "0-50,000 generations",
   "CLUES2 (h 0.5, |s| <= 0.1, 20 sampled trees); iSAFE", "36_CLUES2_allele_trajectory_analysis_plan.md; AGENTS.md"),
 r("Genotype-environment association", "559 M. guttatus in 55 populations", "Genome-wide biallelic SNPs", "QUAL >= 30; DP >= 3; mean depth 5-20", "Pooled missing <= 50%", ">= 0.05 (global)",
   "None", "None for SNP test; window summary on common mask >= 30% callable", "5,849,768 SNPs (omega matrix: 589,818 4-fold SNPs)",
   "Per SNP; WZA over 25-kb windows (>= 5 SNPs)", "BayPass IS covariate model, climate PC1-PC3; WZA", "22_gea_baypass_wza_analysis.md"),
 r("Introgression (Dsuite D, f-branch, fdM)", "662 M. guttatus (three clades) + 9 other taxa; Porch outgroup", "Merged Hutchinson + Coughlan-lab all-sites calls; invariant or biallelic SNP records",
   "Genotype DP >= 3; Hutchinson QUAL >= 30, mean depth 5-20; lab GQ >= 20, mean depth 0.5-2x median", ">= 50% called chromosomes in every taxon; Porch homozygous", "None", "None",
   "SNPable k80 bases", "42,591,582 callable sites; 17,273,267 informative", "Genome-wide; 50-kb windows (diPloSHIC grid)", "Dsuite v0.5 r58 (a547f99)",
   "45_species_level_introgression.md"),
 r("IBD with M. nasutus", "Same taxa as introgression, 856 individuals (guttatus as three clades or six focal groups)", "Common biallelic SNP set from the introgression callset", "As introgression",
   "<= 10% missing per site", "Minor allele count >= 2", "IBDseq internal thinning (r2 <= 0.15 within 500 markers)", "SNPable k80 bases", "12,343,460 SNPs", "Tracts (> 1 cM-equivalent at 4 cM/Mb)",
   "IBDseq r1206 (LOD >= 3); hap-IBD sensitivity", "selection_scans/ibd_fst_species_20261204/README.md"))
stopifnot(nrow(d) == 18, !anyDuplicated(d$Analysis))
# fill counts recorded elsewhere in this project (8 Dec 2026)
fill <- function(a, v) { i <- which(d$Analysis == a); stopifnot(length(i) == 1); if (is.na(d$`Sites or SNPs`[i]) || d$`Sites or SNPs`[i] == "") d$`Sites or SNPs`[i] <<- v }
fill("Diversity, FST, dxy, PBS (25-kb windows)", "9,953 of 13,554 full 25-kb windows pass (135.0 Mb callable); same windows in all six groups")
fill("diPloSHIC sweep classification", "4,693 50-kb targets eligible in all six groups; per-group targets after the SNP filter in the sweep-count table")
cl <- read.delim(file.path(TD, "data/D_clues2_markers.tsv"), check.names = FALSE)
fill("CLUES2 selection coefficients", sprintf("%d high-confidence sweep windows; %d with an eligible iSAFE marker", nrow(cl), sum(!is.na(cl$`Marker position (bp)`))))
write_tab(d, "T_filters", "<NUM> Table. Samples, site sets and filters used in each analysis.", c(
  "One row per analysis family. Blank = no recorded value found in the analysis records (not zero).",
  "SNPable mask = genome positions mappable at k = 80 (SNPable) plus failed-variant positions removed; callability is the fraction of bases outside this mask.",
  "Inherited from source VCF = the upstream variant calls already applied genotype DP >= 3, QUAL >= 30 and mean-depth filters before this analysis.",
  "Sample numbers are diploid individuals. mu = mutation rate per base per generation.",
  "Source = method note or folder (relative to the project root) where the values are recorded."))
