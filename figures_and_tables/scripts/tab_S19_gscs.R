# g:Profiler g:SCS enrichment of genes in current sweep windows (the set used in Fig 6B).
# Sources (read-only): selection_scans/sweep_gene_functional_annotation_20261111/gprofiler_gSCS/results/
#   current_rules_significant_readable.tsv (term names, distinct windows) and current_rules_significant_gSCS.tsv (counts), produced by
#   software/run_current_rules.py + finalize_current_rules.py there (current-rule rerun, 5 Dec 2026; README "Current-rules rerun").
# Fig 6B selection (candidate_genes_current_rules_20261205/software/plot_enrichment_diverging.R): North / South groups, GO BP, KEGG,
#   Pfam, >= 3 distinct sweep windows, one row per group and term (the 'all' set preferred, otherwise the lowest adjusted p).
# Writes tab T_gscs (GO BP / KEGG / Pfam terms with >= 3 windows, all six groups) and data file tables/data/D_gscs (all significant terms).
source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
# write_data: shared helper in table_helpers.R (numbered file names, 8 Dec 2026)
G <- file.path(F, "selection_scans/sweep_gene_functional_annotation_20261111/gprofiler_gSCS/results")
e <- read.delim(file.path(G, "current_rules_significant_readable.tsv"), quote = "")
s <- read.delim(file.path(G, "current_rules_significant_gSCS.tsv"), quote = "")
k <- function(d) paste(d$group, d$sweep_set, d$source, d$term_id); stopifnot(!any(duplicated(k(s))), all(k(e) %in% k(s)))
j <- match(k(e), k(s)); stopifnot(all(abs(s$gSCS_adjusted_p[j] - e$gSCS_adjusted_p) < 1e-12), all(e$gSCS_adjusted_p < 0.05))
SRC <- c(GO_BP = "GO biological process", GO_MF = "GO molecular function", GO_CC = "GO cellular component", GO_legacy_obsolete = "GO (obsolete term)",
         KEGG_pathway = "KEGG pathway", KO = "KEGG orthology", KOG = "KOG", Pfam = "Pfam", Panther = "PANTHER", EC = "Enzyme (EC)")
D <- data.frame(Group = GL[e$group], `Sweep set` = e$sweep_set, Source = SRC[e$source], `Term ID` = e$term_id, Term = e$term_name,
  `Genes in background` = s$background_genes[j], `Background genes with term` = s$background_term_genes[j],
  `Sweep genes` = s$foreground_genes[j], `Sweep genes with term` = s$foreground_term_genes[j], `Sweep windows with term genes` = e$distinct_windows,
  `Fold enrichment` = round(e$fold, 2), `g:SCS adjusted p` = signif(e$gSCS_adjusted_p, 3), Genes = gsub(";", "; ", e$genes), check.names = FALSE)
stopifnot(all(D$`Sweep genes with term` == e$genes_in_term))
D <- D[order(match(D$Group, GL), D$`Sweep set`, D$`g:SCS adjusted p`), ]
write_data(D, "D_gscs", "<NUM> Data. All significant g:Profiler g:SCS terms for genes in sweep windows.",
  c("Foreground: genes overlapping sweep windows of a group (50-kb diPloSHIC targets, >= 200 SNPs, >= 30% callable, P(hard)+P(soft) >= 0.9); sweep set 'all' = any type, or hard / soft / ambiguous by the 3-fold rule (sets with < 5 genes skipped).",
    "Background: all genes overlapping that group's kept 50-kb targets. Native g:Profiler g:SCS multiple-testing correction per source; adjusted p < 0.05.",
    "Sweep windows with term genes: distinct 50-kb windows carrying the term genes; tandem gene clusters inflate gene counts, so terms on 1-2 windows are single-locus clusters."))

# summary table: GO BP / KEGG / Pfam terms supported by >= 3 sweep windows
t <- D[D$Source %in% SRC[c("GO_BP", "KEGG_pathway", "Pfam")] & D$`Sweep windows with term genes` >= 3, ]
fig <- t[t$Group %in% GL[1:4], ]; fig <- fig[order(fig$Group, fig$`Sweep set` != "all", fig$`g:SCS adjusted p`), ]
fig <- fig[!duplicated(paste(fig$Group, fig$Term)), ]
t$`In Fig 6B` <- ifelse(paste(t$Group, t$`Sweep set`, t$`Term ID`) %in% paste(fig$Group, fig$`Sweep set`, fig$`Term ID`), "yes", "")
t$Genes <- NULL; t$`Genes in background` <- NULL
stopifnot(nrow(t) <= 60, sum(t$`In Fig 6B` == "yes") == nrow(fig))
write_tab(t, "T_gscs", "<NUM> Table. Functional enrichment (g:Profiler g:SCS) of genes in sweep windows: terms supported by >= 3 windows.",
  c("Foreground: genes overlapping sweep windows of a group (50-kb diPloSHIC targets, >= 200 segregating SNPs, >= 30% callable, P(hard)+P(soft) >= 0.9). Sweep set: 'all' = any type; hard / soft / ambiguous by the 3-fold rule.",
    "Background: all genes overlapping the group's kept targets (about 22,560 genes). g:SCS adjusted p < 0.05 (native g:Profiler, custom Mimulus GMT, per source).",
    "Shown: GO biological process, KEGG pathway and Pfam terms whose term genes lie in >= 3 distinct sweep windows (tandem clusters on 1-2 windows excluded). In Fig 6B: one row per North / South group and term ('all' set preferred).",
    "Functions are putative (release annotation and Arabidopsis best hits). All significant terms, with gene lists: g:SCS data file."))
cat(dim(t), dim(D), sum(t$`In Fig 6B` == "yes"), "\n")
