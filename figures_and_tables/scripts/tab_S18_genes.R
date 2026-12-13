# genes in current sweep windows and GO-defined trait categories (matches Fig 6A).
# Sources (read-only), selection_scans/candidate_genes_current_rules_20261205/:
#   results/sweep_window_gene_category_summary.tsv, results/candidate_genes_current_windows.tsv,
#   go_categories/{GO_category_counts, sweep_genes_by_GO_category, category_definitions, function_map_gene_key_derived}.tsv,
#   go_categories/inputs/tair.gaf.gz; selection_scans/sweep_gene_functional_annotation_20261111/results/genome_gene_annotations.tsv and
#   enrichment_inputs/go-basic.obo (category GO terms matched by is_a / part_of ancestry, as in go_categories.py).
# Writes tab T_genes (summary per group and clade) and data file tables/data/D_sweep_genes (one row per gene and group window).
source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
# write_data: shared helper in table_helpers.R (numbered file names, 8 Dec 2026)
C <- file.path(F, "selection_scans/candidate_genes_current_rules_20261205"); A <- file.path(F, "selection_scans/sweep_gene_functional_annotation_20261111")
CATS <- c("Flowering and reproduction", "Temperature response", "Water, osmotic and ABA response", "Phenylpropanoid, flavonoid, terpenoid and UV", "Cuticle and wax")
SHORT <- c("Flowering", "Temperature", "Water/ABA", "Phenylprop./UV", "Cuticle/wax")
GA <- c("North anc" = "North core", "North der" = "North frontier", "South anc" = "South core", "South der" = "South frontier",
        "Coast anc" = "Coast core", "Coast der" = "Coast frontier", "North (anc + der)" = "North clade", "South (anc + der)" = "South clade", "Coast (anc + der)" = "Coast clade")

# ---------------- T_genes ----------------
s <- read.delim(file.path(C, "results/sweep_window_gene_category_summary.tsv"), check.names = FALSE)
gc <- read.delim(file.path(C, "go_categories/GO_category_counts.tsv"))
T1 <- data.frame(Unit = GA[s$unit], `Kept 50-kb targets` = s$kept_targets, `Sweep windows` = s$sweep_windows, Hard = s$hard, Soft = s$soft, Ambiguous = s$ambiguous,
                 Genes = s$genes, `Genes in any trait category` = s$genes_in_any_category, check.names = FALSE)
for (k in seq_along(CATS)) {
  v <- s[[CATS[k]]]; r <- gc$ratio[match(paste(s$unit, CATS[k]), paste(gc$group, gc$category))]
  T1[[SHORT[k]]] <- ifelse(is.na(r), as.character(v), sprintf("%d (%.2f)", v, r))
  ok <- !is.na(r); stopifnot(all(v[ok] == gc$sweep_genes[match(paste(s$unit, CATS[k]), paste(gc$group, gc$category))][ok]))
}
stopifnot(nrow(T1) == 9, all(T1$Hard[1:6] + T1$Soft[1:6] + T1$Ambiguous[1:6] == T1$`Sweep windows`[1:6]))
dfn <- read.delim(file.path(C, "go_categories/category_definitions.tsv"))
defs <- sapply(CATS, function(c) paste(sprintf("%s %s", dfn$GO_id[dfn$category == c], dfn$GO_name[dfn$category == c]), collapse = ", "))
write_tab(T1, "T_genes", "<NUM> Table. Sweep windows, genes and GO-defined trait categories per group and clade.",
  c("Sweep windows: 50-kb diPloSHIC targets with >= 200 segregating SNPs and >= 30% callable, P(hard)+P(soft) >= 0.9; hard / soft / ambiguous by the 3-fold rule.",
    "Genes: annotated IM62 v3.1 genes overlapping sweep windows. Clade rows: windows and genes are the union of the core and frontier groups (counted once); their hard / soft / ambiguous columns are summed over the two groups.",
    "Trait categories (a gene can be in several): genes whose GO Biological Process annotation (release GO plus the Arabidopsis best hit's TAIR GO, putative transfer) equals or descends from:",
    paste0(SHORT, ": ", defs),
    "In brackets (group rows): share of sweep-window genes in the category divided by the share among all genes in the group's kept targets; ratios are 0.5-1.4 for the four larger categories; cuticle and wax ratios (0-2.48) rest on 0-3 sweep genes and 35 background genes. Ratios are descriptive (not tested); formal enrichment is in the g:SCS table.",
    "Genes without GO annotation (41% of sweep-window genes, e.g. a GIGANTEA-family gene, Migut.14G279200, in the South and Coast frontiers) are listed in the sweep-gene data file but not assigned to categories. Per-gene list: sweep-gene data file."))

# ---------------- D_sweep_genes ----------------
g <- read.delim(file.path(C, "results/candidate_genes_current_windows.tsv"), check.names = FALSE)
cat_g <- read.delim(file.path(C, "go_categories/sweep_genes_by_GO_category.tsv"))
key <- read.delim(file.path(C, "go_categories/function_map_gene_key_derived.tsv"))
# GO terms behind each category assignment
obo <- readLines(file.path(A, "enrichment_inputs/go-basic.obo")); par <- new.env(); nm <- new.env(); cur <- NA
for (l in obo) {
  if (l == "[Term]" || l == "[Typedef]") { cur <- NA; if (l == "[Term]") cur <- ""; next }
  if (is.na(cur)) next
  if (startsWith(l, "id: ")) { cur <- substring(l, 5); par[[cur]] <- character() }
  else if (startsWith(l, "name: ") && nzchar(cur)) nm[[cur]] <- substring(l, 7)
  else if (startsWith(l, "is_a: ") && nzchar(cur)) par[[cur]] <- c(par[[cur]], strsplit(l, " ")[[1]][2])
  else if (startsWith(l, "relationship: part_of ") && nzchar(cur)) par[[cur]] <- c(par[[cur]], strsplit(l, " ")[[1]][3])
}
memo <- new.env()
anc <- function(t) { if (!is.null(memo[[t]])) return(memo[[t]]); p <- par[[t]]; a <- unique(c(t, unlist(lapply(p, anc)))); memo[[t]] <- a; a }
ann <- read.delim(file.path(A, "results/genome_gene_annotations.tsv"), quote = "")
gaf <- read.delim(gzfile(file.path(C, "go_categories/inputs/tair.gaf.gz")), header = FALSE, comment.char = "!", quote = "", colClasses = "character")
gaf <- gaf[gaf$V9 == "P" & !grepl("NOT", gaf$V4) & gaf$V7 != "ND", ]; gaf$V2 <- toupper(gaf$V2)
cg <- unique(cat_g$gene_id)
gene_terms <- function(id) { r <- ann[ann$gene_id == id, ]; own <- regmatches(r$GO, gregexpr("GO:[0-9]{7}", r$GO))[[1]]
  at <- toupper(sub("\\..*", "", r$Arabidopsis_id)); unique(c(own, if (nzchar(at)) gaf$V5[gaf$V2 == at])) }
dfn_ids <- split(dfn$GO_id, dfn$category)
mt <- sapply(cg, function(id) { ts <- gene_terms(id); ts <- ts[ts %in% ls(par)]
  hits <- ts[sapply(ts, function(t) any(anc(t) %in% unlist(dfn_ids)))]
  paste(sprintf("%s %s", hits, sapply(hits, function(h) nm[[h]])), collapse = "; ") })
stopifnot(all(nzchar(mt)))   # every category gene must have at least one matching term
cats <- tapply(cat_g$category, paste(cat_g$group, cat_g$gene_id), function(x) paste(SHORT[match(unique(x), CATS)], collapse = "; "))
kk <- paste(g$group, g$gene_id)
klab <- tapply(key$lab, paste(key$g, key$gene_id), function(x) paste(unique(x), collapse = "; "))
D <- data.frame(Group = GA[g$group], Chromosome = g$chrom, `Window start (bp)` = g$window_start0, `Window end (bp)` = g$window_end0,
  `P(hard)+P(soft)` = g$score, `P(hard)` = g$P_hard, `P(soft)` = g$P_soft, `Window type` = g$type,
  Gene = g$gene_id, `Gene start (bp)` = g$gene_start0, `Gene end (bp)` = g$gene_end0, `Arabidopsis best hit` = g$Arabidopsis_id,
  `Arabidopsis description` = g$Arabidopsis_function, `Native annotation` = g$native_function,
  `Trait categories` = ifelse(kk %in% names(cats), cats[kk], ""), `Matching GO terms` = ifelse(kk %in% names(cats), mt[g$gene_id], ""),
  `Fig 6A label` = klab[kk],
  `FST pct` = g$FST_pct, `PBS pct` = g$PBS_pct, `XP-EHH pct` = g$XPEHH_pct, `GEA top 5%` = g$GEA_top5, `CLR pct` = g$CLR_pct,
  `HaploSweep WZA p` = signif(g$HaploSweep_WZA_p, 3), `Independent signals in top 5%` = g$n_signals_top5, check.names = FALSE)
D <- D[order(match(D$Group, GA), D$Chromosome, D$`Window start (bp)`, D$`Gene start (bp)`), ]
stopifnot(nrow(D) == 4143, length(unique(paste(D$Group, D$Gene)[nzchar(D$`Trait categories`)])) == length(unique(paste(cat_g$group, cat_g$gene_id))),
          all(names(klab) %in% kk))
# gene counts per group must match the summary table
gs <- tapply(D$Gene, D$Group, function(x) length(unique(x))); stopifnot(all(gs[GA[1:6]] == s$genes[1:6]))
write_data(D, "D_sweep_genes", "<NUM> Data. Genes in sweep windows, with functions, trait categories and window signals.",
  c("One row per gene and group sweep window (50-kb diPloSHIC target, >= 200 SNPs, >= 30% callable, P(hard)+P(soft) >= 0.9; type by the 3-fold rule). Coordinates 0-based, half-open.",
    "Arabidopsis best hit and description: IM62 v3.1 release annotation (putative; orthology not confirmed). Native annotation: release functional annotation.",
    "Trait categories: GO-defined categories (see the sweep-window gene summary table); Matching GO terms: the gene's GO Biological Process terms that equal or descend from a category term.",
    "Fig 6A label: gene number in the function map of North frontier and South frontier (category letter + number).",
    "Signal columns: within-group genome-wide percentiles of the stronger 25-kb half of the window (FST and PBS: own pair / trio; XP-EHH: frontier vs core of the same clade); GEA top 5%: WZA top 5% for any climate PC; CLR pct: SweepFinder2 maximum CLR of the 50-kb window; HaploSweep WZA p of the same target; Independent signals: number of FST/PBS (one signal), XP-EHH, GEA, CLR and HaploSweep in their top 5%."))
cat(dim(T1), dim(D), "\n")
