source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
# all high-confidence diPloSHIC sweep windows (current reporting rules) with other signals and genes.
# Written as a data file (tables/data/D_sweep_windows.tsv + .notes.txt), not a table (user: tables are summaries, <= ~60 rows).
# Sources (definitions copied from the analyses behind Fig 3, so flags match the enrichment table and figure):
#   selection_scans/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv (targets, keep_primary)
#   selection_scans/window_stats_25kb_callable30_20261108/results/pair_stats_25kb.tsv.gz (FST, own der-anc pair, pass_primary)
#   selection_scans/pbs_moments_joint_trios_20261119/inputs/empirical_pbs.tsv.gz (PBS, own trio branch; as pbs_at_sweeps.py)
#   selection_scans/window_stats_25kb_callable30_20261108/results/GEA_author_WZA_25kb.tsv.gz (GEA, master_pass30; as H18)
#   selection_scans/haplosweep_empirical_typing_20261126/results/windows_<group>.tsv (HaploSweep WZA p and window type)
#   selection_scans/sweep_gene_functional_annotation_20261111/results/eligible_window_gene_overlaps.tsv (genes; also used by
#     candidate_genes_current_rules_20261205)
# Tail cut-offs follow sweep_window_stat_enrichment_20261205/software/enrich.py and pbs_at_sweeps.py: 25-kb windows lying in
# the group's kept 50-kb targets; top 5% = value > 95th percentile (type-7 quantile, as numpy). A target is flagged if either 25-kb half is.
SS <- file.path(F, "selection_scans"); options(scipen = 99)   # keys like "Chr_01 25000000", never 2.5e+07
P <- list(north = c("north_anc_node672", "north_der_node968"), south = c("south_anc_node1145_noSCH", "south_der_node1194"),
          coast = c("coast_anc_node997", "coast_der_node1057"))
g2p <- setNames(rep(names(P), each = 2), unlist(P))
h <- read.delim(file.path(SS, "hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv"))
h <- h[h$keep_primary %in% c(TRUE, "True"), ]; h$P <- h$prob_hard + h$prob_soft
h$type <- ifelse(h$P < 0.9, "none", ifelse(h$prob_hard >= 3 * h$prob_soft, "hard", ifelse(h$prob_soft >= 3 * h$prob_hard, "soft", "ambiguous")))
h$key <- paste(h$chrom, h$start0)
# ---- FST (own pair) and PBS (own trio branch), 25-kb windows ----
ps <- read.delim(gzfile(file.path(SS, "window_stats_25kb_callable30_20261108/results/pair_stats_25kb.tsv.gz")))
ps <- ps[ps$pass_primary %in% c(TRUE, "True") & !is.na(ps$fst) & is.finite(ps$fst), ]
pb <- read.delim(gzfile(file.path(SS, "pbs_moments_joint_trios_20261119/inputs/empirical_pbs.tsv.gz")))
pb <- pb[pb$pass_primary %in% c(TRUE, "True"), ]
TRIO <- c(north = "north_der_vs_anc_ref_southanc", south = "south_der_vs_anc_ref_northanc", coast = "coast_der_vs_anc_ref_northanc")
tailflag <- function(chrom, start0, v, keys) {      # returns data.frame target key -> any half in top 5%, max value
  t0 <- start0 %/% 50000 * 50000; k <- paste(chrom, t0); i <- k %in% keys & is.finite(v)
  k <- k[i]; v <- v[i]; cut <- quantile(v, 0.95, type = 7); o <- v > cut
  list(flag = tapply(o, k, any), max = tapply(v, k, max), n_tail_windows = setNames(o, k), cut = cut)
}
sig <- list()
for (g in names(GL)) {
  keys <- h$key[h$group == g]; pp <- P[[g2p[[g]]]]
  x <- ps[(ps$group1 == pp[1] & ps$group2 == pp[2]) | (ps$group1 == pp[2] & ps$group2 == pp[1]), ]
  f <- tailflag(x$chrom, x$start0, x$fst, keys)
  y <- pb[pb$pbs_id == TRIO[[g2p[[g]]]], ]; role <- if (g == pp[2]) "pbs_focal" else "pbs_comparison"
  stopifnot(all(y[[if (g == pp[2]) "focal" else "comparison"]] == g))
  b <- tailflag(y$chrom, y$start0, suppressWarnings(as.numeric(y[[role]])), keys)
  sig[[g]] <- list(fst = f, pbs = b)
}
# ---- GEA (H18 definition) ----
ge <- read.delim(gzfile(file.path(SS, "window_stats_25kb_callable30_20261108/results/GEA_author_WZA_25kb.tsv.gz")))
ge <- ge[ge$master_pass30 %in% c(TRUE, "True"), ]; ge$k <- paste(ge$chrom, ge$start0 %/% 50000 * 50000)
gea1 <- tapply(ge$empirical_top1pct %in% c(TRUE, "True"), ge$k, any); gea5 <- tapply(ge$empirical_top5pct %in% c(TRUE, "True"), ge$k, any)
# ---- genes ----
go <- read.delim(file.path(SS, "sweep_gene_functional_annotation_20261111/results/eligible_window_gene_overlaps.tsv"), quote = "")
go <- unique(go[, c("chrom", "target_start0", "gene_id", "Arabidopsis_id", "Arabidopsis_function")]); go$k <- paste(go$chrom, go$target_start0)
go <- go[order(go$k, go$gene_id), ]
clean <- function(s) { s <- gsub("^\\(\\d+ of \\d+\\) ", "", s); s <- gsub("[\t\n]", " ", s); substr(s, 1, 80) }
genes <- split(go, go$k)
# ---- assemble ----
sw <- h[h$type != "none", ]
sw$`HaploSweep WZA p` <- NA; sw$`HaploSweep type` <- ""
for (g in names(GL)) { hsw <- read.delim(file.path(SS, sprintf("haplosweep_empirical_typing_20261126/results/windows_%s.tsv", g)))
  m <- match(sw$key[sw$group == g], paste(hsw$chrom, hsw$start0)); sw$`HaploSweep WZA p`[sw$group == g] <- hsw$WZA_p[m]
  sw$`HaploSweep type`[sw$group == g] <- ifelse(is.na(m), "", hsw$type_votesum[m]) }
lk <- function(tb, k) { v <- tb[k]; unname(v) }
out <- data.frame(Group = GL[sw$group], Chromosome = sw$chrom, Start = sw$start0 + 1, End = sw$start0 + 50000,
  `P(hard)` = round(sw$prob_hard, 3), `P(soft)` = round(sw$prob_soft, 3), `P(hard)+P(soft)` = round(sw$P, 3), Type = sw$type,
  `Segregating SNPs` = sw$S, `Callable fraction` = round(sw$callable_fraction, 3), check.names = FALSE)
out$`HaploSweep WZA p` <- signif(sw$`HaploSweep WZA p`, 3)
out$`HaploSweep top 5%` <- ifelse(is.na(sw$`HaploSweep WZA p`), NA, sw$`HaploSweep WZA p` <= 0.05)
out$`HaploSweep top 1%` <- ifelse(is.na(sw$`HaploSweep WZA p`), NA, sw$`HaploSweep WZA p` <= 0.01)
out$`HaploSweep type` <- ifelse(out$`HaploSweep top 5%` %in% TRUE, sw$`HaploSweep type`, "")
out$`GEA top 1%` <- lk(gea1, sw$key); out$`GEA top 5%` <- lk(gea5, sw$key)
for (st in c("fst", "pbs")) { nm <- c(fst = "FST", pbs = "PBS")[[st]]
  out[[paste(nm, "max")]] <- NA; out[[paste(nm, "top 5%")]] <- NA
  for (g in names(GL)) { j <- sw$group == g; s <- sig[[g]][[st]]
    out[[paste(nm, "max")]][j] <- round(lk(s$max, sw$key[j]), 4); out[[paste(nm, "top 5%")]][j] <- lk(s$flag, sw$key[j]) } }
oth <- split(h$group[h$type != "none"], h$key[h$type != "none"])
out$`Sweep window in other groups` <- mapply(function(k, g) paste(GL[setdiff(oth[[k]], g)], collapse = ", "), sw$key, sw$group)
gg <- lapply(sw$key, function(k) genes[[k]])
out$Genes <- sapply(gg, function(d) if (is.null(d)) 0L else nrow(d))
out$`Gene IDs` <- sapply(gg, function(d) if (is.null(d)) "" else paste(d$gene_id, collapse = "; "))
out$`Arabidopsis best hits` <- sapply(gg, function(d) { if (is.null(d)) return(""); d <- d[d$Arabidopsis_id != "", ]
  paste(sprintf("%s (%s)", d$Arabidopsis_id, clean(d$Arabidopsis_function)), collapse = "; ") })
out$Group <- factor(out$Group, levels = GL); out <- out[order(out$Group, out$Chromosome, out$Start), ]; out$Group <- as.character(out$Group)
# ---- checks ----
stopifnot(nrow(out) == 914)
h19 <- read.delim(file.path(SS, "hardsoft_colonization_hypotheses_20261112/results/H19_diploshic_current_rules_counts.tsv"))
tb <- table(out$Group, out$Type); gs <- c("North anc" = "North ancestral", "North der" = "North derived", "South anc" = "South ancestral", "South der" = "South derived", "Coast anc" = "Coast ancestral", "Coast der" = "Coast derived")
for (i in seq_len(nrow(h19))) stopifnot(tb[gs[[h19$g[i]]], "hard"] == h19$Freq.hard[i], tb[gs[[h19$g[i]]], "soft"] == h19$Freq.soft[i])
h18 <- read.delim(file.path(SS, "hardsoft_colonization_hypotheses_20261112/results/H18_GEA_overlap_diploshic_haplosweep.tsv")); h18 <- h18[h18$sweep_set == "diPloSHIC", ]
for (i in seq_len(nrow(h18))) stopifnot(sum(out$`GEA top 1%`[out$Group == GL[[h18$group[i]]]], na.rm = TRUE) == h18$overlap[i])
ov <- read.delim(file.path(SS, "sweep_window_stat_enrichment_20261205/results/diploshic_haplosweep_overlap.tsv")); ov <- ov[ov$haplosweep_tail == 0.05, ]
for (i in seq_len(nrow(ov))) stopifnot(sum(out$`HaploSweep top 5%`[out$Group == GL[[ov$group[i]]]], na.rm = TRUE) == ov$overlap[i])
en <- read.delim(file.path(SS, "sweep_window_stat_enrichment_20261205/results/stat_tail_enrichment_diploshic.tsv"))
en <- en[en$stat == "fst" & en$quantile == 0.05 & en$sweep_set == "all", ]
for (i in seq_len(nrow(en))) { g <- en$group[i]; s <- sig[[g]]$fst   # number of 25-kb sweep windows in the FST tail
  n <- sum(s$n_tail_windows[names(s$n_tail_windows) %in% sw$key[sw$group == g]])
  stopifnot(sum(names(s$n_tail_windows) %in% sw$key[sw$group == g]) == en$sweep_windows[i], abs(n / en$sweep_windows[i] - en$frac_in_tail[i]) < 1e-3) }
DD <- file.path(O, "tables/data"); dir.create(DD, showWarnings = FALSE)
write.table(out, file.path(DD, "D_sweep_windows.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
writeLines(c("<NUM> Data. All high-confidence sweep windows.","One row per group and 50-kb target with P(hard)+P(soft) >= 0.9, after removing SNP-poor targets (< 200 within-group segregating SNPs or < 30% callable). Start and End are 1-based, inclusive (IM62 v3 assembly).",
    "Type: shared 3-fold rule (hard if P(hard) >= 3 P(soft), soft if P(soft) >= 3 P(hard), otherwise ambiguous).",
    "HaploSweep: WZA empirical p of the same target; top 5% / top 1% = WZA p <= 0.05 / 0.01; HaploSweep type (summed vote support >= 0.75 hard, <= 0.25 soft) given for top-5% targets. Empty = target without HaploSweep score.",
    "GEA: either 25-kb half of the target in the BayPass WZA empirical top 1% (or 5%) for any of climate PC1-3; empty = no GEA window passing the 30% callable filter.",
    "FST: Hudson FST between the group and its sister (ancestral vs derived of the same clade); PBS: branch of this group in its derived-ancestral-reference trio. max = larger of the two 25-kb halves; top 5% = either half above the group's 95th percentile over 25-kb windows in its kept targets.",
    "Sweep window in other groups: other groups where the same target is also a high-confidence sweep window (any type).",
    "Genes: annotated IM62 v3.1 genes overlapping the 50-kb target; Arabidopsis best hits are putative (orthology not confirmed), functions truncated to 80 characters.",
    "These are classifier calls and outlier flags, not confirmed causal loci; neighbouring targets are not independent."), file.path(DD, "D_sweep_windows.notes.txt"))
finish_data("D_sweep_windows"); cat("D_sweep_windows", dim(out), "\n")
