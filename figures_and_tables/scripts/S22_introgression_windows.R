# Panel letters are written into the titles.
# the eight nasutus-introgression x South sweep windows not shown in Fig 7D.
# Same construction as Fig 7D: Relate local tree at the window's core SNP (s27; South der, South anc and nasutus haplotypes, topology
# only) plus nasutus-like core-allele frequency from original called genotypes (s26). Panel titles give the window, the South sweep
# call(s) (current rules) and every gene in the 50-kb window with an Arabidopsis best-hit symbol (g:Convert, s30; best hits only).
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg); library(ape); library(ggtree)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
I <- file.path(F, "selection_scans/species_level_introgression_20261113")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R"))
B <- 8; TXT <- B / 2.845

C26 <- read.delim(file.path(I, "results/s26_overlap_cores.tsv"))
C26$k <- paste0(C26$chrom, "_", C26$core_pos1); C26$win <- sprintf("%s:%.2f", C26$chrom, C26$start0 / 1e6)
shown_fig7 <- c("Chr_08_17334392", "Chr_09_21062494", "Chr_09_21919171")
C26 <- C26[!C26$k %in% shown_fig7, ]; stopifnot(nrow(C26) == 8)
gs <- read.delim(file.path(I, "results/s30_overlap_genes_with_symbols.tsv"), na.strings = c("", "NA"))
gs <- gs[!duplicated(gs$gene_id), ]
gene_line <- function(w) { g <- gs[gs$window == w, ]; s <- g$Arabidopsis_symbol
  s <- s[!is.na(s) & !grepl("^AT[1-5CM]G[0-9]+$", s)]; s <- unique(sub("^At", "", s))
  n <- nrow(g); nm <- if (length(s)) paste0(paste0(s, "-like"), collapse = ", ") else "none with a named best hit"
  sprintf("%d gene%s: %s", n, ifelse(n == 1, "", "s"), nm) }
type_line <- function(t) { x <- strsplit(t, ",")[[1]]; x <- sub("south_anc:", "South core ", x); x <- sub("south_der:", "South frontier ", x); paste(x, collapse = "; ") }

keep <- c("South frontier", "South core", "nasutus"); klab <- c("gutt. South frontier", "gutt. South core", "M. nasutus")
NAS_COL <- "#5E3C99"   # same as Fig 7
tcol <- c(GROUP[c("South frontier", "South core")], nasutus = NAS_COL); acol <- c("nasutus-like" = "black", other = "grey85")
panel <- function(r) { cr <- C26[r, ]; k <- cr$k
  tr <- read.tree(text = readLines(file.path(I, "work/species_genealogy", paste0(k, ".tree.newick")))[1])
  tp <- read.delim(file.path(I, "work/species_genealogy", paste0(k, ".tips.tsv"))); tp$label <- as.character(tp$tip)
  if (mean(tp$core_derived[tp$taxon == "nasutus"]) < .5) tp$core_derived <- 1 - tp$core_derived
  tp$taxon <- to_cf(tp$taxon); tp <- tp[tp$taxon %in% keep, ]; tr <- keep.tip(tr, intersect(tr$tip.label, tp$label))
  tp$group <- factor(tp$taxon, levels = keep); tp$allele <- factor(ifelse(tp$core_derived == 1, "nasutus-like", "other"), levels = names(acol))
  pt <- ggtree(tr, branch.length = "none", linewidth = .12) %<+% tp[, c("label", "group", "allele")] +
    geom_tile(data = td_filter(isTip), aes(x = x + 2, fill = group), width = 2.5, height = 1) +
    geom_tile(data = td_filter(isTip), aes(x = x + 5, fill = allele), width = 2.5, height = 1) +
    scale_fill_manual(values = c(tcol, acol), breaks = c(keep, names(acol)), labels = c(klab, "nasutus-like allele", "other allele"), name = NULL, drop = FALSE) +
    theme(legend.position = "none")
  fq <- c(`South frontier` = cr$f_South_der, `South core` = cr$f_South_anc, nasutus = cr$f_nasutus)
  pd <- do.call(rbind, lapply(keep, function(x) data.frame(group = factor(x, levels = keep), allele = factor(names(acol), levels = names(acol)), v = c(fq[x], 1 - fq[x]))))
  pp <- ggplot(pd, aes(x = 1, y = v, fill = allele)) + geom_col(width = 1, colour = "white", linewidth = .15) + coord_polar(theta = "y", clip = "off") +
    facet_wrap(~ group, ncol = 1, strip.position = "left") + scale_fill_manual(values = acol, guide = "none") +
    geom_text(data = pd[pd$allele == "nasutus-like", ], aes(x = 1, y = .5, label = sprintf("%.2f", v)), inherit.aes = FALSE, size = TXT, nudge_x = .9) +
    theme_void() + theme(strip.text.y.left = element_text(size = B, angle = 0, hjust = 1, family = "Helvetica"), panel.spacing = unit(2, "pt"), plot.margin = margin(0, 0, 0, 0))
  ttl <- sprintf("%s Mb\n%s\n%s", cr$win, type_line(cr$types), gene_line(cr$win))
  (pt + pp + plot_layout(widths = c(2.4, 1))) + plot_annotation(title = ttl,
    theme = theme(plot.title = element_text(size = B, hjust = 0, lineheight = 0.95, family = "Helvetica", margin = margin(b = 2, l = 12)))) }
# panel letters as bold 10-pt tags, as in all other figures
pl <- lapply(seq_len(nrow(C26)), function(r) wrap_elements(full = panel(r)) + labs(tag = LETTERS[r]) +
  theme(plot.tag.position = c(0.005, 0.995), plot.tag = element_text(face = "bold", size = 10, family = "Helvetica", hjust = 0, vjust = 1)))
# shared legend (dummy plot with the same fills)
ld <- data.frame(k = factor(c(klab, "nasutus-like allele", "other allele"), levels = c(klab, "nasutus-like allele", "other allele")), x = 1)
lg <- ggplot(ld, aes(x, x, fill = k)) + geom_tile() + scale_fill_manual(values = setNames(c(tcol, acol), levels(ld$k)), name = NULL) +
  guides(fill = guide_legend(nrow = 1)) + theme_void() + theme(legend.position = "bottom", legend.text = element_text(size = B, family = "Helvetica"), legend.key.size = unit(0.3, "cm"))
lg <- patchwork::guide_area()
fig <- wrap_plots(pl, ncol = 2) / (ggplot(ld, aes(x, x, fill = k)) + geom_tile(alpha = 0) + scale_fill_manual(values = setNames(c(tcol, acol), levels(ld$k)), name = NULL) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(alpha = 1))) + theme_void() +
  theme(legend.position = "inside", legend.position.inside = c(.5, .5), legend.text = element_text(size = B, family = "Helvetica"), legend.key.size = unit(0.3, "cm"))) +
  plot_layout(heights = c(1, 0.04))
ggsave(file.path(O, "figures/S22_Fig_introgression_windows.png"), fig, width = 7.5, height = 8.75, dpi = 400, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/S22_Fig_introgression_windows.pdf"), fig, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
write.table(data.frame(panel = LETTERS[seq_len(nrow(C26))], window = C26$win, core_pos1 = C26$core_pos1, sweep = sapply(C26$types, type_line),
                       genes = sapply(C26$win, gene_line), f_South_der = round(C26$f_South_der, 3), f_South_anc = round(C26$f_South_anc, 3),
                       f_nasutus = round(C26$f_nasutus, 3)), file.path(O, "figures/S22_Fig_introgression_windows_panels.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("done\n")
