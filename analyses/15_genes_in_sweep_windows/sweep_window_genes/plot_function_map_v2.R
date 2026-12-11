# chromosome function map v2, layout after Xiao et al. 2023 PNAS Fig 3E (user request).
# Vertical chromosome outlines; every current sweep window (score >= 0.9, kept targets, any type) as a grey line across the chromosome;
# genes in sweep windows that belong to a GO-defined trait category as coloured lines across the chromosome (same width), labelled with
# category letter + number (F1, F2, ... numbered along the genome) next to the chromosome, with a short leader where labels are moved
# apart. Gene key: go_categories/function_map_gene_key_<set>.tsv.
suppressPackageStartupMessages({library(ggplot2); library(ragg); library(ggrepel)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; D <- file.path(F, "selection_scans/candidate_genes_current_rules_20261205")
source(file.path(F, "paper_figures_plosbio_20261204/style/ch4_palette.R"))
h6 <- read.delim(file.path(F, "selection_scans/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv"))
gl <- c(north_anc_node672 = "North anc", north_der_node968 = "North der", south_anc_node1145_noSCH = "South anc",
        south_der_node1194 = "South der", coast_anc_node997 = "Coast anc", coast_der_node1057 = "Coast der")
len <- aggregate(end0 ~ chrom, h6, max); len$c <- as.integer(sub("Chr_", "", len$chrom))
sw <- h6[h6$keep_primary %in% c(TRUE, "True") & h6$central_sweep_score >= 0.9, ]; sw$g <- gl[sw$group]; sw$c <- as.integer(sub("Chr_", "", sw$chrom))
fn <- read.delim(file.path(D, "go_categories/sweep_genes_by_GO_category.tsv")); fn$g <- fn$group; fn$c <- as.integer(sub("Chr_", "", fn$chrom))
LET <- c("Flowering and reproduction" = "F", "Temperature response" = "T", "Water, osmotic and ABA response" = "W",
         "Phenylpropanoid, flavonoid, terpenoid and UV" = "P", "Cuticle and wax" = "C")
fmap <- function(groups, tag, width = 7.5, height = 4.2) {
  f <- fn[fn$g %in% groups, ]; f$pos <- (f$gene_start0 + f$gene_end0) / 2; f <- f[order(f$g, f$category, f$c, f$pos), ]
  f$id <- ave(seq_len(nrow(f)), f$g, f$category, FUN = seq_along); f$lab <- paste0(LET[f$category], f$id)
  write.table(f[, c("g", "lab", "category", "gene_id", "chrom", "gene_start0", "gene_end0", "sweep_type", "Arabidopsis_function")],
              file.path(D, sprintf("go_categories/function_map_gene_key_%s.tsv", tag)), sep = "\t", quote = FALSE, row.names = FALSE)
  # one label per window and category (genes numbered consecutively, so a cluster reads e.g. "W8-11")
  f$win <- f$window_start0
  L <- do.call(rbind, lapply(split(f, list(f$g, f$category, f$c, f$win), drop = TRUE), function(x) {
    data.frame(g = x$g[1], category = x$category[1], c = x$c[1], pos = mean(x$pos),
               lab = if (nrow(x) == 1) x$lab[1] else paste0(LET[x$category[1]], min(x$id), "-", max(x$id))) }))
  f$g <- factor(f$g, levels = groups); L$g <- factor(L$g, levels = groups); L$category <- factor(L$category, levels = names(FUNCTION))
  s <- sw[sw$g %in% groups, ]; s$g <- factor(s$g, levels = groups)
  ch <- expand.grid(c = len$c, g = factor(groups, levels = groups)); ch$len <- len$end0[match(ch$c, len$c)]
  w <- 0.18
  ggplot() +
    geom_rect(data = ch, aes(xmin = c - w, xmax = c + w, ymin = 0, ymax = len / 1e6), fill = "white", colour = "grey30", linewidth = 0.3) +
    geom_segment(data = s, aes(x = c - w, xend = c + w, y = (start0 + 25000) / 1e6, yend = (start0 + 25000) / 1e6), colour = "grey60", linewidth = 0.3) +
    geom_segment(data = f, aes(x = c - w, xend = c + w, y = pos / 1e6, yend = pos / 1e6, colour = category), linewidth = 0.7) +
    geom_text_repel(data = L, aes(x = c + w, y = pos / 1e6, label = lab, colour = category), size = 1.9, hjust = 0, direction = "y", nudge_x = 0.1,
                    xlim = c(NA, NA), segment.size = 0.15, min.segment.length = 0.05, box.padding = 0.08, point.padding = 0, force = 1, force_pull = 0.5, seed = 1,
                    max.overlaps = Inf, show.legend = FALSE) +
    facet_wrap(~ g, nrow = 1) + scale_y_reverse(name = "Position (Mb)", breaks = seq(0, 35, 10)) +
    scale_x_continuous(breaks = 1:14, labels = 1:14, expand = c(0.02, 0)) + scale_colour_manual(values = FUNCTION, name = NULL, drop = FALSE) +
    guides(colour = guide_legend(nrow = 2, override.aes = list(linewidth = 1.5))) + labs(x = "Chromosome") + theme_ch4(7) +
    theme(legend.position = "bottom", legend.text = element_text(size = 6), axis.line.x = element_blank(), axis.ticks.x = element_blank(), strip.text = element_text(size = 8))
}
if (!exists("ASSEMBLE")) {
p4 <- fmap(c("North anc", "North der", "South anc", "South der"), "north_south", 7.5, 4.2)
ggsave(file.path(D, "figures/function_map_v2_north_south.png"), p4 + facet_wrap(~ g, nrow = 2), width = 7.5, height = 8, dpi = 400, device = agg_png, bg = "white")
ggsave(file.path(D, "figures/function_map_v2_north_south.pdf"), p4 + facet_wrap(~ g, nrow = 2), width = 7.5, height = 8, device = grDevices::cairo_pdf)
p2 <- fmap(c("North der", "South der"), "derived", 7.5, 4.2)
ggsave(file.path(D, "figures/function_map_v2_derived.png"), p2, width = 7.5, height = 4.6, dpi = 400, device = agg_png, bg = "white")
cat("done\n")
}
