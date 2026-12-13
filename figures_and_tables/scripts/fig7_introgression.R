# nasutus introgression figure (plan Fig 8), PLOS Biology width 7.5 in (height fitted).
# A  f-branch (native Dsuite Fbranch, p < 0.01) on the taxon tree (code reused from species_level_introgression s10).
# B  six focal groups + taxa: Hudson FST (upper) and IBDseq Mb per pair in tracts > 1 cM-eq (lower); numbers only for nasutus
#    pairs (ibd_fst_species results).
# C  nasutus-introgression x sweep windows (top 5% fdM x P(H)+P(S) >= 0.9 any type; s25 tier I2 x S2): observed bars with the
#    circular-shift null 95% interval as a dashed bar (s32).
# D  Relate local trees at the core SNP of three windows (South der, South anc, nasutus haplotypes; topology) with nasutus-like
#    allele frequency (original calls) (s27 trees, s26 cores).
# E  the same three windows over 550 kb: fdM, dxy to nasutus, P(H)+P(S), FST, pi, Tajima's D, and the genes in the 50-kb window
#    (s19 composites W9, W7, W10).
# Names are identical in A and B: M. <species>; guttatus clades "gutt. North/Coast/South" and groups "gutt. North anc" etc. in clade colour.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg); library(ggnewscale); library(ape); library(ggtree)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
I <- file.path(F, "selection_scans/species_level_introgression_20261113"); Q <- file.path(F, "selection_scans/ibd_fst_species_20261204")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R"))   # >= 8 pt text (8 Dec 2026)
B <- 8
small <- small8
# y breaks kept away from both edges of each stacked track (edges are shared), at most two per track
inner_breaks <- function(l) { d <- diff(l); b <- pretty(l, 4); b <- b[b >= l[1] + 0.1 * d & b <= l[2] - 0.3 * d]; b[which.min(abs(b - (l[1] + 0.35 * d)))] }  # one labelled break per short track (8 pt)
x_inner <- function(l) { d <- diff(l); b <- pretty(l, 4); b[b >= l[1] + 0.06 * d & b <= l[2] - 0.06 * d] }
NAME <- c(gutN = "gutt. North", gutC = "gutt. Coast", gutS = "gutt. South", north_anc = "gutt. North core", north_der = "gutt. North frontier",
          coast_anc = "gutt. Coast core", coast_der = "gutt. Coast frontier", south_anc = "gutt. South core", south_der = "gutt. South frontier",
          nasutus = "M. nasutus", laciniatus = "M. laciniatus", glaucescens = "M. glaucescens", corallinus = "M. corallinus",
          southern_decorus = "M. decorus (S)", northern_decorus = "M. decorus (N)", tilingii = "M. tilingii", caespitosa = "M. caespitosa", minor = "M. minor")
ncol_of <- function(k) ifelse(grepl("^gutN$|^north_", k), CLADE[["North"]], ifelse(grepl("^gutC$|^coast_", k), CLADE[["Coast"]], ifelse(grepl("^gutS$|^south_", k), CLADE[["South"]], "black")))
grab <- function(file, upto, subs = list()) { L <- readLines(file); L <- L[seq_len(grep(upto, L, fixed = TRUE)[1] - 1)]
  for (s in subs) L <- gsub(s[1], s[2], L, fixed = TRUE); L }

# ---- A: f-branch ----
eA <- new.env()
eval(parse(text = grab(file.path(I, "software/s10_plot_fbranch.R"), "des<-'#B", list(
  c("size=2.0,show.legend", "size=2.81,show.legend"), c("theme_minimal(base_size=8)", "theme_minimal(base_size=8,base_family='Helvetica')"),
  c("legend.key.height=unit(14,'mm')", "legend.key.height=unit(8,'mm')"), c("linewidth=.45", "linewidth=.3")))), envir = eA)
with(eA, {
  tipk <- ifelse(rows <= nt, tr$tip.label[pmin(rows, nt)], NA); sc <- 0.32   # row tree compressed horizontally (10 Dec 2026: narrower so heatmap cells are larger)
  p_tree$layers[[1]]$data <- transform(seg, x = x * sc, xend = xend * sc)
  dl <- p_tree$layers[[2]]$data; p_tree$layers[[2]]$data <- transform(dl, x = x * sc); p_tree$layers[[2]]$mapping$xend <- NULL; p_tree$layers[[2]]$aes_params$xend <- maxd * sc + .2
  lt$lab <- ifelse(lt$tip, NAME[tipk], ""); p_tree$layers[[3]]$data <- transform(lt, x = x); p_tree$layers[[3]]$mapping$x <- NULL; p_tree$layers[[3]]$aes_params$x <- maxd * sc + .3
  p_tree$layers[[3]]$aes_params$size <- TXT; p_tree$layers[[3]]$aes_params$colour <- ifelse(lt$tip, ncol_of(tipk), "black")
  p_tree$layers[[3]]$aes_params$fontface <- "plain"; p_tree$layers[[3]]$mapping$fontface <- NULL
  p_tree <- p_tree + scale_x_continuous(limits = c(0, maxd * sc + 9.6), expand = c(0, 0))
  p_top$layers[[2]] <- NULL
  p_top <- p_top + scale_y_continuous(limits = c(-maxd - .25, .3), expand = c(0, 0))
  p_heat$layers[[2]]$data <- transform(M, txt = ifelse(!is.na(fb) & fb >= 0.1, sub("^0\\.", ".", txt), ""))   # 8 Dec 2026: leading zero dropped to fit 8 pt
  p_heat <- p_heat + scale_x_discrete(labels = NAME[cols], position = "bottom") +
    theme(axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1, size = B, colour = ncol_of(cols)),
          legend.position = "bottom", legend.key.width = unit(10, "mm"), legend.key.height = unit(2.5, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.title = element_text(size = B, vjust = 0.8), legend.text = element_text(size = B))
  sc_fb <- p_heat$scales$get_scales("fill"); sc_fb$name <- "f-branch"   # plain text: the f[b] subscript printed at 5.6 pt
})
pA <- with(eA, p_top + p_tree + p_heat + plot_layout(design = c(area(1, 2, 1, 2), area(2, 1, 2, 1), area(2, 2, 2, 2)), widths = c(0.36, 1), heights = c(.1, 1)))

# ---- B: FST / IBD, numbers only for nasutus pairs ----
f <- read.delim(file.path(Q, "results/fst_all_pairs.tsv")); f <- f[f$mode == "diploid", ]
ib <- read.delim(file.path(Q, "results/ibd_ibdseq_group_pair_summary.tsv")); ib <- ib[ib$design == "B_six_groups", ]
ord <- c("north_anc", "north_der", "glaucescens", "coast_anc", "coast_der", "south_anc", "south_der", "nasutus", "laciniatus", "corallinus",
         "southern_decorus", "northern_decorus", "tilingii", "caespitosa", "minor")
key <- function(a, b) paste(pmin(a, b), pmax(a, b))
g <- expand.grid(i = seq_along(ord), j = seq_along(ord)); g$a <- ord[g$i]; g$b <- ord[g$j]
g$fst <- setNames(f$hudson_fst, key(f$pop1, f$pop2))[key(g$a, g$b)]; g$ibd <- setNames(ib$Mb_per_pair_gt1cMeq, key(ib$group1, ib$group2))[key(g$a, g$b)]
g$x <- factor(NAME[g$b], levels = NAME[ord]); g$y <- factor(NAME[g$a], levels = rev(NAME[ord])); g$nas <- g$a == "nasutus" | g$b == "nasutus"
up <- g[g$j > g$i, ]; lo <- g[g$j < g$i, ]; lo$lib <- log10(lo$ibd + 0.01)
fmt_ibd <- function(v) ifelse(v == 0, "0", ifelse(v < 0.01, "<.01", sprintf("%.2f", v)))
pB <- ggplot() + geom_tile(data = up, aes(x, y, fill = fst), colour = "white", linewidth = .3) +
  geom_text(data = up[up$nas, ], aes(x, y, label = sub("^0\\.", ".", sprintf("%.2f", fst))), colour = "white", size = TXT) +
  scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, .8), name = "FST (upper)", guide = guide_colourbar(title.position = "top", order = 2)) + new_scale_fill() +
  geom_tile(data = lo, aes(x, y, fill = lib), colour = "white", linewidth = .3) +
  geom_text(data = lo[lo$nas, ], aes(x, y, label = sub("^0\\.", ".", fmt_ibd(ibd)), colour = lib > 0.3), size = TXT) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  scale_fill_viridis_c(option = "rocket", direction = -1, limits = c(-2, 1.5), oob = scales::squish, breaks = log10(c(0, 0.1, 1, 10) + 0.01),
                       labels = c("0", "0.1", "1", "10+"), name = "IBD Mb/pair >1 cM-eq\n(lower)", guide = guide_colourbar(title.position = "top", order = 1)) +
  geom_tile(data = g[g$i == g$j, ], aes(x, y), fill = "grey95", colour = "white", linewidth = .3) +
  geom_tile(data = g[g$nas, ], aes(x, y), fill = NA, colour = "black", linewidth = .3) +
  scale_x_discrete(limits = unname(NAME[ord])) + scale_y_discrete(limits = rev(unname(NAME[ord]))) +   # 8 Dec 2026: no coord_equal, cells wider than tall to fit 8-pt numbers
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = B, base_family = "Helvetica") + theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 50, hjust = 1, size = B, colour = ncol_of(ord)),
    axis.text.y = element_text(size = B, colour = rev(ncol_of(ord))), legend.title = element_text(size = B), legend.text = element_text(size = B),
    legend.key.height = unit(2.5, "mm"), legend.key.width = unit(7, "mm"), legend.position = "bottom", legend.box = "horizontal",
    legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, -30))

# ---- C: introgression x selection overlap with null interval ----
nl <- read.delim(file.path(I, "results/s32_overlap_null_interval.tsv")); gn <- read.delim(file.path(I, "results/s30_overlap_genes_with_symbols.tsv"))
nl$g <- factor(ifelse(grepl("der", nl$group), "South frontier", "South core"), levels = c("South core", "South frontier"))
nl$genes <- sapply(nl$group, function(x) sum(grepl(x, gn$groups)))
pC <- ggplot(nl, aes(g)) + geom_col(aes(y = overlap, fill = g), width = 0.6, colour = "grey30", linewidth = 0.25) +
  geom_errorbar(aes(ymin = null_mean, ymax = null_mean), width = 0.6, linetype = "dashed", linewidth = 0.5) +
  geom_text(aes(y = pmax(overlap, null_mean) + 0.5, label = sprintf("p = %.2f\n%d\ngenes", p, genes)), size = TXT, lineheight = 0.9, vjust = 0) +
  scale_fill_manual(values = GROUP, guide = "none") + scale_x_discrete(labels = c("South\ncore", "South\nfrontier")) +
  scale_y_continuous(limits = c(0, 14.5), expand = c(0, 0), breaks = seq(0, 10, 5)) + labs(x = NULL, y = "Introgressed\nsweep windows\n(dashed = expected)") + theme_ch4(B) + small

# ---- D: local genealogies ----
C26 <- read.delim(file.path(I, "results/s26_overlap_cores.tsv"))
sel <- data.frame(k = c("Chr_08_17334392", "Chr_09_21062494", "Chr_09_21919171"), lab = c("IBR5-like, HAC1-like", "TPD1-like", "4CL2-like"),
                  comp = c("W9_nasutus_South_IBR5_HAC1", "W7_nasutus_South_der", "W10_nasutus_South_4CL2"))
keep <- c("South frontier", "South core", "nasutus"); klab <- c("gutt. South frontier", "gutt. South core", "M. nasutus")
NAS_COL <- "#5E3C99"   # 8 Dec 2026 (user): purple, distinct from the South anc red (palette nasutus #AA3377 was too similar)
tcol <- c(GROUP[c("South frontier", "South core")], nasutus = NAS_COL); acol <- c("nasutus-like" = "black", other = "grey85")
gpan <- lapply(seq_len(nrow(sel)), function(r) { k <- sel$k[r]; cr <- C26[paste0(C26$chrom, "_", C26$core_pos1) == k, ]
  tr <- read.tree(text = readLines(file.path(I, "work/species_genealogy", paste0(k, ".tree.newick")))[1])
  tp <- read.delim(file.path(I, "work/species_genealogy", paste0(k, ".tips.tsv"))); tp$label <- as.character(tp$tip)
  if (mean(tp$core_derived[tp$taxon == "nasutus"]) < .5) tp$core_derived <- 1 - tp$core_derived
  tp$taxon <- to_cf(tp$taxon); tp <- tp[tp$taxon %in% keep, ]; tr <- keep.tip(tr, intersect(tr$tip.label, tp$label))
  tp$group <- factor(tp$taxon, levels = keep); tp$allele <- factor(ifelse(tp$core_derived == 1, "nasutus-like", "other"), levels = names(acol))
  pt <- ggtree(tr, branch.length = "none", linewidth = .12) %<+% tp[, c("label", "group", "allele")] +
    geom_tile(data = td_filter(isTip), aes(x = x + 2, fill = group), width = 2.5, height = 1) +
    geom_tile(data = td_filter(isTip), aes(x = x + 5, fill = allele), width = 2.5, height = 1) +
    scale_fill_manual(values = c(tcol, acol), breaks = c(keep, names(acol)), labels = c(klab, "nasutus-like allele", "other allele"), name = NULL, drop = FALSE) +
    labs(title = sprintf("%s\n%s:%.2f Mb", sel$lab[r], cr$chrom, cr$start0 / 1e6)) +
    theme(plot.title = element_text(size = B, face = "bold.italic", hjust = 0, margin = margin(b = 3, l = 22)), legend.text = element_text(size = B, family = "Helvetica"), legend.key.size = unit(0.25, "cm"))
  fq <- c(`South frontier` = cr$f_South_der, `South core` = cr$f_South_anc, nasutus = cr$f_nasutus)
  plab <- c("South frontier", "South core", "nasutus")
  pd <- do.call(rbind, lapply(keep, function(x) data.frame(group = factor(plab[match(x, keep)], levels = plab), allele = factor(names(acol), levels = names(acol)), v = c(fq[x], 1 - fq[x]))))
  pp <- ggplot(pd, aes(x = 1, y = v, fill = allele)) + geom_col(width = 1, colour = "white", linewidth = .15) + coord_polar(theta = "y", clip = "off") +
    facet_wrap(~ group, ncol = 1, strip.position = "left") + scale_fill_manual(values = acol, guide = "none") +
    geom_text(data = pd[pd$allele == "nasutus-like", ], aes(x = 1, y = .5, label = sprintf("%.2f", v)), inherit.aes = FALSE, size = TXT, nudge_x = .9) +
    theme_void() + theme(strip.text.y.left = element_text(size = B, angle = 0, hjust = 1, family = "Helvetica"), panel.spacing = unit(2, "pt"), plot.margin = margin(0, 0, 0, 0))
  pt + pp + plot_layout(widths = c(1.3, 1)) })
pD <- wrap_plots(gpan, nrow = 1) + plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

# ---- E: compact locus panels for the three windows (style of the gene figure) ----
ann <- read.delim(file.path(F, "selection_scans/sweep_gene_functional_annotation_20261111/results/genome_gene_annotations.tsv"))
sym <- read.delim(file.path(I, "results/s30_overlap_genes_with_symbols.tsv"), na.strings = c("", "NA"))
TL <- c(f_dM = "fdM", dxy = "dxy to M. nasutus", diploshic = "P(H)+P(S)", FST_anc_der = "FST core-frontier", pi = "pi", TajimaD = "Tajima's D")
gmap <- c(south_anc_node1145_noSCH = "South core", south_der_node1194 = "South frontier")
scol <- c(GROUP[c("South core", "South frontier")], "South vs nasutus" = NAS_COL, "Coast vs nasutus" = "grey60")
locus_intro <- function(r) {
  js <- jsonlite::fromJSON(file.path(I, "work/composites", paste0(sel$comp[r], ".core.json"))); s0 <- js$start0; ch <- js$chrom
  tk <- read.delim(file.path(I, "work/composites", paste0(sel$comp[r], ".tracks.tsv")))
  tk$series <- ifelse(tk$group %in% names(gmap), gmap[tk$group], NA)
  tk$series[tk$track == "dxy_P2P3"] <- "South vs nasutus"; tk$series[tk$track == "dxy_P1P3"] <- "Coast vs nasutus"
  tk$series[tk$track %in% c("f_dM", "FST_anc_der")] <- "South frontier"; tk$track[tk$track %in% c("dxy_P2P3", "dxy_P1P3")] <- "dxy"
  tk <- tk[tk$track %in% names(TL), ]; tk <- tk[!duplicated(tk[, c("track", "series", "start0")]), ]
  tk$stat <- factor(TL[tk$track], levels = TL); tk$mid <- (tk$start0 + tk$end0) / 2; tk <- tk[order(tk$series, tk$mid), ]
  lab <- data.frame(stat = factor(TL, levels = TL), x = (s0 - 245000) / 1e6)
  ptk <- ggplot(tk, aes(mid / 1e6, value)) + annotate("rect", xmin = s0 / 1e6, xmax = (s0 + 50000) / 1e6, ymin = -Inf, ymax = Inf, fill = "grey88") +
    geom_line(aes(colour = series, group = series), linewidth = 0.45) +
    facet_wrap(~ stat, ncol = 1, scales = "free_y") + scale_colour_manual(values = scol, breaks = names(scol), labels = c("gutt. South core", "gutt. South frontier", "South vs M. nasutus", "Coast vs M. nasutus"), guide = guide_legend(nrow = 1), name = NULL) +
    scale_x_continuous(limits = c(s0 - 250000, s0 + 300000) / 1e6, expand = c(0, 0), breaks = x_inner) + scale_y_continuous(breaks = inner_breaks, expand = expansion(c(0.12, 0.15))) +
    labs(x = paste0(ch, " (Mb)"), y = NULL) + theme_ch4(B) + small +
    theme(strip.text = element_text(size = B, face = "bold", hjust = 0, margin = margin(1, 0, 1, 2)), strip.background = element_blank(), panel.spacing = unit(0.1, "lines"), panel.border = element_rect(colour = "grey85", fill = NA, linewidth = 0.25),
          axis.line.y = element_blank(), legend.position = "bottom") + guides(colour = guide_legend(nrow = 2, override.aes = list(linewidth = 1)))
  gn <- ann[ann$chrom == ch & ann$gene_end0 > s0 & ann$gene_start0 < s0 + 50000, c("gene_id", "gene_start0", "gene_end0", "strand")]
  gn <- gn[order(gn$gene_start0), ]; gn$s <- pmax(gn$gene_start0, s0); gn$e <- pmin(gn$gene_end0, s0 + 50000)
  sy <- sym$Arabidopsis_symbol[match(gn$gene_id, sym$gene_id)]
  gn$foc <- !is.na(sy) & sy %in% c("IBR5", "HAC1", "TPD1", "4CL2")
  gn$lab <- ifelse(gn$foc, paste0(sy, "-like"), "")  # only the named genes are labelled (other genes: arrows)
  gn$mid <- (gn$s + gn$e) / 2; half <- pmax(nchar(gn$lab), 1) * 1700 / 2 * B / 7
  gn$l <- pmin(gn$s, gn$mid - half); gn$r <- pmax(gn$e, gn$mid + half); ends <- c(); gn$row <- NA
  for (j in seq_len(nrow(gn))) { k <- which(ends < gn$l[j] - 1200)[1]; if (is.na(k)) { ends <- c(ends, gn$r[j]); k <- length(ends) } else ends[k] <- gn$r[j]; gn$row[j] <- k }
  gn$y <- -3 * gn$row; gn$x0 <- ifelse(gn$strand == "-", gn$e, gn$s); gn$x1 <- ifelse(gn$strand == "-", gn$s, gn$e)
  pg <- ggplot(gn) + geom_segment(aes(x = x0 / 1e3, xend = x1 / 1e3, y = y, yend = y, colour = foc), linewidth = 0.9, arrow = arrow(length = unit(0.05, "in"), angle = 25, type = "closed")) +
    geom_text(aes(x = pmin(pmax(mid, s0 + half), s0 + 50000 - half) / 1e3, y = y - 1.95, label = lab, colour = foc, fontface = ifelse(foc, "bold", "plain")), size = TXT) +
    scale_colour_manual(values = c(`TRUE` = "#B8860B", `FALSE` = "grey40"), guide = "none") +
    scale_x_continuous(limits = c(s0, s0 + 50000) / 1e3, breaks = (s0 + c(0, 25000, 50000)) / 1e3, labels = function(x) sprintf("%.3f", x / 1e3), expand = c(0.1, 0)) + scale_y_continuous(limits = c(min(gn$y) - 3.3, -2.2)) +
    labs(x = "Sweep window (Mb)", y = NULL) + coord_cartesian(clip = "off") + theme_ch4(B) + small +
    theme(plot.margin = margin(2, 6, 2, 2), axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank())
  (ptk / pg) + plot_layout(heights = c(6, 1.3)) }
pE <- wrap_plots(lapply(seq_len(nrow(sel)), locus_intro), nrow = 1) + plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-4, 0, 0, 0))

if (!exists("NO_SAVE")) {
W <- function(p) wrap_elements(full = p)
fig <- (((W(pA) | W(pB)) + plot_layout(widths = c(1.03, 0.97))) / ((W(pC) | W(pD)) + plot_layout(widths = c(1.25, 4.4))) / W(pE)) +
  plot_layout(heights = c(3.45, 2.2, 3.3)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10), plot.tag.position = c(0, 1.02), plot.margin = margin(10, 2, 2, 2))
ggsave(file.path(O, "figures/Fig7_introgression.png"), fig, width = 7.5, height = 8.75, dpi = 400, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/Fig7_introgression.pdf"), fig, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
cat("done\n")
}
