# assembled gene figure (PLOS Biology full page, 7.5 x 8.75 in).
# Layout (5 Dec 2026, results order): A = function map, B = enrichment, C = featured alleles, D, E = loci.
# (old letters below)
# A, B: compact loci (SLD1-like, North der; 4CL2-like, South der): statistic tracks over the 550-kb context, gene zoom, EHH of both core
#       alleles in the focal group.
# C:    frequency of the two featured alleles in the six groups (original calls).
# D:    g:SCS enrichment, North left / South right (terms with >= 3 sweep windows).
# E:    trait-related GO categories of genes in sweep windows, North der and South der.
# Panel code: candidate_genes_current_rules_20261205/software/{plot_locus_compact.R, plot_enrichment_diverging.R,
# plot_function_map_v2.R}; data as documented in that folder's README.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
ASSEMBLE <- TRUE
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; C <- file.path(F, "selection_scans/candidate_genes_current_rules_20261205"); O <- file.path(F, "paper_figures_plosbio_20261204")
# Panel functions: local presentation copies (software/fig6_panels.R) of the plot code in candidate_genes_current_rules_20261205
# (8 Dec 2026: >= 8 pt text, non-overlapping labels, EHH step functions with haplotype n); data unchanged.
source(file.path(O, "software/fig6_panels.R"))
B <- 8
small <- small8
loc <- function(label) {
  x <- locus(which(P$label == label), base = B, parts = TRUE)
  x$ehh <- x$ehh + labs(title = NULL)
  ((x$tracks / x$genes) + plot_layout(heights = c(5, 2.5))) | (plot_spacer() / x$ehh / plot_spacer() + plot_layout(heights = c(0.35, 1, 0.55)))
}
A <- loc("SLD1-like desaturase") + plot_layout(widths = c(2.4, 1))
Bp <- loc("4CL2-like") + plot_layout(widths = c(2.4, 1))
# C: featured alleles in all six groups
s <- read.delim(file.path(C, "results/shared_genes_six_groups.tsv"), check.names = FALSE)
fg <- data.frame(gene = c("Migut.02G169200", "Migut.04G114600"), lab = c("SLD1-like (North frontier allele)", "4CL2-like (South frontier allele)"))
fq <- do.call(rbind, lapply(seq_len(nrow(fg)), function(k) { r <- s[s$gene_id == fg$gene[k], ]
  data.frame(gene = fg$lab[k], group = factor(GROUP_ORDER, levels = GROUP_ORDER), freq = as.numeric(unlist(r[paste0("freq_", GROUP_OLD)]))) }))
fq$gene <- factor(fq$gene, levels = fg$lab)
pC <- ggplot(fq, aes(group, freq, fill = group, colour = group)) + geom_col(width = 0.65, linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", freq)), vjust = -0.35, size = TXT, colour = "grey20") + facet_wrap(~ gene, ncol = 1) +
  scale_fill_manual(values = setNames(ifelse(grepl("frontier", GROUP_ORDER), "white", GROUP), GROUP_ORDER), guide = "none") + scale_colour_manual(values = GROUP, guide = "none") +
  scale_y_continuous(limits = c(0, 1.15), breaks = c(0, 0.5, 1)) + labs(x = NULL, y = "Allele frequency") + theme_ch4(B) + small +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), strip.text = element_text(size = B, face = "bold"))
pD <- lollipop + small + theme(legend.box = "vertical", legend.margin = margin(0, 0, 0, 0))
pE <- fmap(c("North frontier", "South frontier"), "frontier") + small
# Order follows the results: genome-wide function of sweep genes (A, B), the two featured alleles (C), then the two loci (D, E).
W <- function(p) wrap_elements(full = p)
fig <- (W(pE) / ((W(pD) | W(pC)) + plot_layout(widths = c(2.1, 1))) / (W(A) | W(Bp))) +
  plot_layout(heights = c(3.0, 2.3, 3.45)) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 10))
ggsave(file.path(O, "figures/Fig6_genes.png"), fig, width = 7.5, height = 8.75, dpi = 400, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/Fig6_genes.pdf"), fig, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
cat("done\n")
