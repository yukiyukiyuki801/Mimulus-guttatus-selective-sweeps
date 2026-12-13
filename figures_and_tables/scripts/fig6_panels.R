# local copies of the Fig 6 panel functions from
# selection_scans/candidate_genes_current_rules_20261205/software/{plot_locus_compact.R, plot_enrichment_diverging.R,
# plot_function_map_v2.R} (that folder is only read). Data, statistics and panel content are unchanged; presentation changes only:
# all text >= 8 pt (PLOS Biology), non-overlapping function-map labels, staggered gene labels kept clear of the core-SNP line,
# y-axis breaks kept inside each track's data range, EHH drawn as step functions for both alleles with haplotype n in the legend.
# The gene-key table written by the original fmap() is NOT rewritten here (it already exists in the source folder).
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg); library(ggrepel)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; D <- file.path(F, "selection_scans/candidate_genes_current_rules_20261205"); V <- file.path(D, "data_v2")
source(file.path(F, "paper_figures_plosbio_20261204/style/ch4_palette.R"))
source(file.path(F, "paper_figures_plosbio_20261204/software/theme_min8.R"))

# ---------------- locus panels ----------------
P <- read.delim(file.path(V, "pages.tsv"))
SL <- c(diPloSHIC = "P(H)+P(S)", FST = "FST", PBS = "PBS", pi = "pi", tajimas_d = "Tajima's D", XPEHH = "XP-EHH", CLR = "CLR")
# y breaks kept away from both panel edges (stacked tracks share edges), at most two per track
inner_breaks <- function(l) { d <- diff(l); b <- pretty(l, 4); b <- b[b >= l[1] + 0.1 * d & b <= l[2] - 0.3 * d]; b[which.min(abs(b - (l[1] + 0.35 * d)))] }  # one labelled break per short track (8 pt)
locus <- function(i, base = 8, parts = FALSE) {
  m <- P[i, ]; rd <- function(x) read.delim(file.path(V, sprintf("p%02d_%s.tsv", m$page, x)))
  fr <- rd("freq"); eh <- rd("ehh"); tr <- rd("tracks"); rf <- rd("refs"); gn <- rd("genes"); s0 <- m$window_start0; core <- m$core_position1
  tr$mid <- (tr$start + tr$end) / 2; tr$stat <- factor(SL[tr$stat], levels = SL); rf$stat <- factor(SL[rf$stat], levels = SL); rf <- rf[!is.na(rf$value), ]
  tr$series <- factor(to_cf(tr$series), levels = GROUP_ORDER); tr$lin <- ifelse(grepl("frontier", tr$series), "der", "anc"); tr <- tr[order(tr$series, tr$mid), ]
  lab <- data.frame(stat = factor(SL, levels = SL), x = (s0 - 245000) / 1e6)
  ptk <- ggplot(tr, aes(mid / 1e6, value)) + annotate("rect", xmin = s0 / 1e6, xmax = (s0 + 50000) / 1e6, ymin = -Inf, ymax = Inf, fill = "grey88") +
    geom_line(aes(colour = series, group = series), linewidth = 0.55) +
    geom_text(data = lab, aes(x = x, y = Inf, label = stat), inherit.aes = FALSE, hjust = 0, vjust = 1.2, size = TXT, fontface = "bold") +
    facet_wrap(~ stat, ncol = 1, scales = "free_y") +
    scale_colour_manual(values = GROUP, name = NULL) + guides(colour = guide_legend(override.aes = list(linewidth = 1))) +
    scale_x_continuous(limits = c(s0 - 250000, s0 + 300000) / 1e6, expand = c(0, 0), breaks = function(l) pretty(l, 4)) +
    scale_y_continuous(breaks = inner_breaks, expand = expansion(c(0.12, 0.45))) +
    labs(x = paste0(m$chrom, " (Mb)"), y = NULL) + theme_ch4(base) +
    theme(strip.text = element_blank(), panel.spacing = unit(0, "lines"), panel.border = element_rect(colour = "grey85", fill = NA, linewidth = 0.25), axis.line.y = element_blank(), legend.position = "top", legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(0, "pt"))
  # genes in the 50-kb window: arrows with the label beside each arrow (right, or left if it would leave the window or cross the dotted
  # core-SNP line); arrow + label packed into rows so that nothing overlaps (8 Dec 2026)
  gn <- gn[order(gn$start), ]; gn$s <- pmax(gn$start, s0); gn$e <- pmin(gn$end, s0 + 50000); gn$foc <- gn$focal %in% c(TRUE, "True")
  gn$lab <- ifelse(gn$foc, paste0(m$label), sub("Migut\\.[0-9]+G", "", gn$gene_id))
  wl <- nchar(gn$lab) * 1750 * base / 8       # label width in bp at 8 pt, measured on the rendered panel (~1.7 kb per character)
  right_ok <- gn$e + 400 + wl <= s0 + 51500 & !(core > gn$e & core < gn$e + 400 + wl)
  left_ok <- gn$s - 400 - wl >= s0 & !(core < gn$s & core > gn$s - 400 - wl)
  gn$side <- ifelse(right_ok, "R", ifelse(left_ok, "L", ifelse(gn$e + 400 + wl <= s0 + 51500, "R", "L")))
  gn$lx <- ifelse(gn$side == "R", gn$e + 400, gn$s - 400)
  gn$l <- ifelse(gn$side == "R", gn$s, gn$s - 400 - wl); gn$r <- ifelse(gn$side == "R", gn$e + 400 + wl, gn$e)
  ends <- c(); gn$row <- NA
  for (j in order(gn$l)) { k <- which(ends < gn$l[j] - 1200)[1]; if (is.na(k)) { ends <- c(ends, gn$r[j]); k <- length(ends) } else ends[k] <- gn$r[j]; gn$row[j] <- k }
  gn$y <- -gn$row; gn$x0 <- ifelse(gn$strand == "-", gn$e, gn$s); gn$x1 <- ifelse(gn$strand == "-", gn$s, gn$e)
  # dotted core-SNP line is interrupted at rows whose label would otherwise be crossed by it
  hit <- unique(gn$y[ifelse(gn$side == "R", gn$lx < core & gn$lx + wl > core, gn$lx - wl < core & gn$lx > core)])
  yb <- sort(c(min(gn$y) - 0.5, -0.5, hit - 0.42, hit + 0.42)); vl <- data.frame(y0 = yb[c(TRUE, FALSE)], y1 = yb[c(FALSE, TRUE)])
  vl <- vl[vl$y1 > vl$y0, ]
  pg <- ggplot(gn) + geom_segment(data = vl, aes(x = core / 1e3, xend = core / 1e3, y = y0, yend = y1), linetype = "dotted", linewidth = 0.35) +
    geom_segment(aes(x = x0 / 1e3, xend = x1 / 1e3, y = y, yend = y, colour = foc), linewidth = 0.9, arrow = arrow(length = unit(0.05, "in"), angle = 25, type = "closed")) +
    geom_text(aes(x = lx / 1e3, y = y, label = lab, colour = foc, fontface = ifelse(foc, "bold", "plain"), hjust = ifelse(side == "R", 0, 1)), size = TXT) +
    scale_colour_manual(values = c(`TRUE` = "#B8860B", `FALSE` = "grey40"), guide = "none") +
    scale_x_continuous(limits = c(s0, s0 + 50000) / 1e3, expand = c(0.01, 0), breaks = seq(s0, s0 + 50000, 25000) / 1e3) + scale_y_continuous(limits = c(min(gn$y) - 0.5, -0.5)) +
    labs(x = "Sweep window (kb)", y = NULL) + coord_cartesian(clip = "off") + theme_ch4(base) + theme(plot.margin = margin(2, 14, 2, 2), axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank())
  fr$group <- factor(to_cf(fr$group), levels = GROUP_ORDER)
  pf <- ggplot(fr, aes(group, freq, colour = group, fill = group)) + geom_col(width = 0.6, linewidth = 0.6) +
    geom_text(aes(label = sprintf("%.2f", freq)), vjust = -0.4, size = TXT, colour = "grey20") +
    scale_fill_manual(values = setNames(ifelse(grepl("frontier", GROUP_ORDER), "white", GROUP), GROUP_ORDER), guide = "none") + scale_colour_manual(values = GROUP, guide = "none") +
    scale_y_continuous(limits = c(0, 1.12), breaks = c(0, 0.5, 1)) + scale_x_discrete(labels = function(x) sub(".* ", "", x)) +
    labs(x = NULL, y = paste0("Freq. ", m$enriched_base, " allele")) + theme_ch4(base)
  # EHH is a step function of distance: value holds from each marker outward to the next marker, on both sides of the core SNP
  eh$allele <- factor(eh$allele, levels = c("focal-enriched", "other")); eh$side <- ifelse(eh$distance_bp < 0, "L", "R")
  core0 <- eh[eh$distance_bp == 0, ]; core0$side <- "L"; eh <- rbind(eh, core0)
  eh <- eh[order(eh$allele, eh$side, abs(eh$distance_bp)), ]
  nh <- tapply(eh$n_haplotypes, eh$allele, max)
  z <- eh$distance_bp[eh$EHH >= 0.05] / 1e3; w <- max(1, max(abs(z)) * 1.1)
  pe <- ggplot(eh, aes(distance_bp / 1e3, EHH, colour = allele, group = interaction(allele, side))) + geom_step(direction = "hv", linewidth = 0.45) +
    scale_colour_manual(values = c(`focal-enriched` = GROUP[[to_cf(m$group)]], other = "grey60"),
                        labels = c(sprintf("enriched\n(n = %d)", nh[["focal-enriched"]]), sprintf("other\n(n = %d)", nh[["other"]])), name = NULL) +
    coord_cartesian(xlim = c(-w, w)) + scale_y_continuous(breaks = c(0, 0.5, 1), limits = c(0, 1.02)) + labs(x = "kb from SNP", y = "EHH") + theme_ch4(base) +
    theme(legend.position = "top", legend.direction = "vertical", legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
          legend.key.size = unit(0.25, "cm"), legend.background = element_blank())
  list(tracks = ptk, genes = pg, freq = pf, ehh = pe, meta = m)
}

# ---------------- enrichment lollipop ----------------
e <- read.delim(file.path(F, "selection_scans/sweep_gene_functional_annotation_20261111/gprofiler_gSCS/results/current_rules_significant_readable.tsv"))
gle <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core", south_der_node1194 = "South frontier")
e$g <- gle[e$group]; e <- e[!is.na(e$g) & e$source %in% c("GO_BP", "KEGG_pathway", "Pfam") & e$distinct_windows >= 3, ]
e <- e[order(e$g, e$sweep_set != "all", e$gSCS_adjusted_p), ]; e <- e[!duplicated(paste(e$g, e$term_name)), ]
e$term <- e$term_name
e$clade <- sub(" .*", "", e$g); e$x <- ifelse(e$clade == "North", -1, 1) * -log10(e$gSCS_adjusted_p)
both <- names(which(tapply(e$clade, e$term_name, function(x) length(unique(x)) == 2)))
ord <- aggregate(x ~ term + term_name, e, function(v) v[which.max(abs(v))]); ord <- ord[order(ord$x), ]
e$term <- factor(e$term, levels = ord$term[order(sign(ord$x), -abs(ord$x))])
lab <- data.frame(term = levels(e$term)); lab$bold <- sub(" \\(.*", "", lab$term) %in% both
e$g <- factor(to_cf(e$g), levels = GROUP_ORDER[1:4]); lim <- max(abs(e$x)) * 1.1
lollipop <- ggplot(e, aes(x, term, colour = g)) + geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.3) +
  geom_vline(xintercept = c(-1, 1) * -log10(0.05), colour = "grey75", linewidth = 0.25, linetype = "dotted") +
  geom_segment(aes(x = 0, xend = x, yend = term), linewidth = 0.6) + geom_point(aes(size = distinct_windows)) +
  annotate("text", x = c(-lim, lim), y = length(levels(e$term)) + 0.9, label = c("North", "South"), hjust = c(0, 1), fontface = "bold", size = TXT) +
  scale_colour_manual(values = GROUP, name = NULL) + scale_size_area(max_size = 3.2, breaks = c(3, 6, 12), name = "Sweep windows") +
  scale_x_continuous(limits = c(-lim, lim), labels = function(v) abs(v)) + scale_y_discrete(expand = expansion(add = c(0.6, 1.4))) +
  labs(x = "-log10(g:SCS adjusted p)", y = NULL) + theme_ch4(8) +
  theme(axis.text.y = element_text(face = ifelse(lab$bold, "bold", "plain")), legend.position = "right", legend.box = "vertical", legend.margin = margin(0, 0, 0, 0))

# ---------------- function map ----------------
h6 <- read.delim(file.path(F, "selection_scans/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv"))
gl6 <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core",
         south_der_node1194 = "South frontier", coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")
len <- aggregate(end0 ~ chrom, h6, max); len$c <- as.integer(sub("Chr_", "", len$chrom))
sw <- h6[h6$keep_primary %in% c(TRUE, "True") & h6$central_sweep_score >= 0.9, ]; sw$g <- to_cf(gl6[sw$group]); sw$c <- as.integer(sub("Chr_", "", sw$chrom))
fn <- read.delim(file.path(D, "go_categories/sweep_genes_by_GO_category.tsv")); fn$g <- to_cf(fn$group); fn$c <- as.integer(sub("Chr_", "", fn$chrom))
LET <- c("Flowering and reproduction" = "F", "Temperature response" = "T", "Water, osmotic and ABA response" = "W",
         "Phenylpropanoid, flavonoid, terpenoid and UV" = "P", "Cuticle and wax" = "C")
fmap <- function(groups, tag) {
  f <- fn[fn$g %in% groups, ]; f$pos <- (f$gene_start0 + f$gene_end0) / 2; f <- f[order(f$g, f$category, f$c, f$pos), ]
  f$id <- ave(seq_len(nrow(f)), f$g, f$category, FUN = seq_along); f$lab <- paste0(LET[f$category], f$id)
  f$win <- f$window_start0
  L <- do.call(rbind, lapply(split(f, list(f$g, f$category, f$c, f$win), drop = TRUE), function(x) {
    data.frame(g = x$g[1], category = x$category[1], c = x$c[1], pos = mean(x$pos),
               lab = if (nrow(x) == 1) x$lab[1] else paste0(LET[x$category[1]], min(x$id), "-", max(x$id))) }))
  f$g <- factor(f$g, levels = groups); L$g <- factor(L$g, levels = groups); L$category <- factor(L$category, levels = names(FUNCTION))
  s <- sw[sw$g %in% groups, ]; s$g <- factor(s$g, levels = groups)
  ch <- expand.grid(c = len$c, g = factor(groups, levels = groups)); ch$len <- len$end0[match(ch$c, len$c)]
  w <- 0.14
  ggplot() +
    geom_rect(data = ch, aes(xmin = c - w, xmax = c + w, ymin = 0, ymax = len / 1e6), fill = "white", colour = "grey30", linewidth = 0.3) +
    geom_segment(data = s, aes(x = c - w, xend = c + w, y = (start0 + 25000) / 1e6, yend = (start0 + 25000) / 1e6), colour = "grey60", linewidth = 0.3) +
    geom_segment(data = f, aes(x = c - w, xend = c + w, y = pos / 1e6, yend = pos / 1e6, colour = category), linewidth = 0.7) +
    geom_label_repel(data = L, aes(x = c + w, y = pos / 1e6, label = lab, colour = category), size = TXT, hjust = 0, direction = "y", nudge_x = 0.12,
                    fill = scales::alpha("white", 0.85), label.size = 0, label.padding = unit(0.02, "lines"), label.r = unit(0, "lines"),
                    segment.size = 0.15, min.segment.length = 0.05, box.padding = 0.04, point.padding = 0, force = 3, force_pull = 0.2, seed = 1,
                    max.iter = 1e6, max.time = 20, max.overlaps = Inf, show.legend = FALSE) +
    facet_wrap(~ g, ncol = 1) + scale_y_reverse(name = "Position (Mb)", breaks = seq(0, 30, 10), expand = expansion(c(0.06, 0.04))) +
    scale_x_continuous(breaks = 1:14, labels = 1:14, expand = c(0.01, 0), limits = c(0.7, 14.8)) + scale_colour_manual(values = FUNCTION, name = NULL, drop = FALSE) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(linewidth = 1.5))) + labs(x = "Chromosome") + theme_ch4(8) +
    theme(legend.position = "bottom", legend.box.spacing = unit(0, "pt"), axis.line.x = element_blank(), axis.ticks.x = element_blank(), strip.text = element_text(size = 8, face = "bold"),
          legend.key.size = unit(0.3, "cm"), legend.margin = margin(0, 0, 0, 0))
}
