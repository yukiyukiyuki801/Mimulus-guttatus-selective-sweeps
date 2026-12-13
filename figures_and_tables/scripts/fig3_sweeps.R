# sweep-results figure (plan Fig 3), PLOS Biology width 7.5 in.
# A  raw diPloSHIC five-class calls (argmax, no cutoff) per group as vertical stacked bars, count (percent) inside each segment, and hard / (hard + soft). (Replaces sketch + genome tracks, user 5 Dec 2026.)
# (B removed.)
# C  sweep types per group: diPloSHIC windows and HaploSweep WZA top-5% windows (typed by summed SNP votes) (share of hard / soft / ambiguous; n above bars).
# D  UpSet plot of diPloSHIC sweep windows (any type, >= 0.9) shared among the six groups (H16 patterns).
# E  diPloSHIC x HaploSweep (WZA top 5%) windows per group as horizontal bars: diPloSHIC only | both | HaploSweep only; expected overlap and circular-shift star.
# F  other signals at diPloSHIC sweep windows: fold enrichment in the top 5% tail (low tail for pi and Tajima's D; GEA top 1%),
#    circular-shift p (sweep_window_stat_enrichment_20261205, H18).
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204"); S <- file.path(F, "selection_scans")
H <- file.path(S, "hardsoft_colonization_hypotheses_20261112/results"); E <- file.path(S, "sweep_window_stat_enrichment_20261205/results")
HS <- file.path(S, "haplosweep_empirical_typing_20261126/results")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R"))   # >= 8 pt text (8 Dec 2026)
suppressPackageStartupMessages(library(ggrepel))
B <- 8
small <- small8
gl <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core",
        south_der_node1194 = "South frontier", coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")
TY <- SWEEP[c("hard", "soft", "ambiguous")]

# ---- A: raw diPloSHIC five-class calls (argmax, no score cutoff; SNP-poor targets removed) ----
h6 <- read.delim(file.path(H, "H6_targets_with_SNP_counts.tsv")); h6 <- h6[h6$keep_primary %in% c(TRUE, "True"), ]
CL <- c(hard = "Hard", soft = "Soft", linkedHard = "Linked hard", linkedSoft = "Linked soft", neutral = "Neutral")
# 10 Dec 2026 (user): original hard/soft/neutral colours; linked classes in ochre so they are not confused with panel C's grey ambiguous
CLC <- c(Hard = "#3F007D", Soft = "#9E9AC8", "Linked hard" = "#4D4D4D", "Linked soft" = "#8A8A8A", Neutral = "#E3E3E3")   # hard/soft as panel C; linked classes darker greys than panel C ambiguous (#BDBDBD)
DARK <- c("Hard", "Linked hard")   # white text on these segments, black elsewhere
fc <- as.data.frame(table(g = gl[h6$group], cls = h6$predicted_class)); fc$tot <- ave(fc$Freq, fc$g, FUN = sum); fc$f <- fc$Freq / fc$tot
fc$g <- factor(to_cf(fc$g), levels = GROUP_ORDER); fc$cls <- factor(CL[as.character(fc$cls)], levels = rev(CL))
tt <- aggregate(Freq ~ g, fc, sum); hs <- fc[fc$cls == "Hard", ]; ss <- fc[fc$cls == "Soft", ]
tt$share <- hs$Freq[match(tt$g, hs$g)] / (hs$Freq[match(tt$g, hs$g)] + ss$Freq[match(tt$g, ss$g)])
# Vertical stacked bars (10 Dec 2026, user): one bar per group, every segment labelled inside the bar with "count (percent)".
# Labels sit at the segment midpoint; where neighbouring segments are too thin for 8-pt text, labels are spread apart vertically within
# the bar (minimum gap MG) and a short tick links each moved label to its segment. Same counts as before.
fc <- fc[order(fc$g, as.integer(fc$cls)), ]   # stack bottom -> top: Hard, Soft, Linked hard, Linked soft, Neutral
fc <- fc[order(fc$g, -as.integer(fc$cls)), ]; fc$ymid <- ave(fc$f, fc$g, FUN = function(v) cumsum(v) - v / 2)
MG <- 0.075
spread <- function(m) { o <- order(m); y <- m[o]; for (k in 1:200) { y[1] <- max(y[1], MG / 2); for (i in seq_along(y)[-1]) y[i] <- max(y[i], y[i - 1] + MG)
  n <- length(y); y[n] <- min(y[n], 1 - MG / 2); for (i in rev(seq_len(n - 1))) y[i] <- min(y[i], y[i + 1] - MG) }; r <- m; r[o] <- y; r }
fc$ylab <- ave(fc$ymid, fc$g, FUN = spread)
fc$lab <- paste0(format(fc$Freq, big.mark = ","), " (", ifelse(fc$f < 0.01, "<1", round(100 * fc$f)), "%)")
fc$x <- as.numeric(fc$g); BW <- 0.82
fc$y0 <- fc$ymid - fc$f / 2   # segment under each (possibly moved) label decides black or white text
fc$under <- sapply(seq_len(nrow(fc)), function(i) { z <- fc[fc$g == fc$g[i], ]; as.character(z$cls[which(fc$ylab[i] >= z$y0 & fc$ylab[i] < z$y0 + z$f)[1]]) })
xlab_n <- setNames(paste0(tt$g, "\nn = ", format(tt$Freq, big.mark = ",")), tt$g)
pA <- ggplot(fc, aes(x, f, fill = cls)) + geom_col(width = BW, position = position_stack()) +
  geom_segment(data = fc[abs(fc$ylab - fc$ymid) > 0.004, ], aes(x = x - BW / 2 + 0.02, xend = x - BW / 2 + 0.09, y = ymid, yend = ylab, colour = as.character(cls) %in% DARK & under %in% DARK), inherit.aes = FALSE, linewidth = 0.3) +
  geom_text(aes(x = x + 0.035, y = ylab, label = lab, colour = as.character(cls) %in% DARK & under %in% DARK), inherit.aes = FALSE, size = TXT, family = "Helvetica") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  scale_fill_manual(values = CLC, breaks = CL, name = "diPloSHIC class") +
  scale_x_continuous(breaks = seq_along(levels(fc$g)), labels = xlab_n[levels(fc$g)], expand = c(0.01, 0.01)) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = c(0, 0)) + labs(x = NULL, y = "Fraction of 50-kb windows") +
  theme_ch4(B) + small + theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), legend.justification = "left") +
  guides(fill = guide_legend(nrow = 1, title.position = "left"))
pA2 <- ggplot(tt, aes(factor(to_cf(g), levels = GROUP_ORDER), share, fill = g)) + geom_col(width = 0.88) + scale_fill_manual(values = GROUP, guide = "none") +
  geom_text(aes(y = pmax(share, 0.09) - 0.045, label = sub("^0", "", sprintf("%.2f", share)), colour = g %in% c("North core", "South core", "Coast core")), size = TXT) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  labs(x = NULL, y = "Hard / (hard + soft)") + theme_ch4(B) + small + theme(axis.text.x = element_text(angle = 40, hjust = 1))
pA <- (pA | pA2) + plot_layout(widths = c(4.2, 1.55))

# ---- C: sweep types per group, both methods ----
d1 <- read.delim(file.path(H, "H19_diploshic_current_rules_counts.tsv"))
d1 <- data.frame(g = d1$g, method = "diPloSHIC\n(windows)", hard = d1$Freq.hard, soft = d1$Freq.soft, ambiguous = d1$Freq.ambiguous)
d2 <- read.delim(file.path(HS, "window_summary.tsv")); d2 <- d2[d2$WZA == 0.05, ]   # WZA top 5% windows, typed by summed SNP votes
d2 <- data.frame(g = gl[d2$group], method = "HaploSweep\n(WZA top 5% windows)", hard = d2$hard, soft = d2$soft, ambiguous = d2$ambig)
dc <- rbind(d1, d2); dc$n <- dc$hard + dc$soft + dc$ambiguous; dc$share <- dc$hard / (dc$hard + dc$soft)
cl <- do.call(rbind, lapply(c("hard", "soft", "ambiguous"), function(k) data.frame(g = dc$g, method = dc$method, type = k, f = dc[[k]] / dc$n)))
cl$g <- factor(to_cf(cl$g), levels = GROUP_ORDER); cl$type <- factor(cl$type, levels = c("ambiguous", "soft", "hard")); dc$g <- factor(to_cf(dc$g), levels = GROUP_ORDER)
pC <- ggplot(cl, aes(g, f, fill = type)) + geom_col(width = 0.75) + facet_wrap(~ method, ncol = 1) +
  geom_text(data = dc, aes(g, 1.04, label = format(n, big.mark = ",")), inherit.aes = FALSE, size = TXT, vjust = 0) +
  geom_point(data = dc, aes(g, share), inherit.aes = FALSE, shape = 23, fill = "white", size = 1.6, stroke = 0.4) +
  scale_fill_manual(values = TY, breaks = c("hard", "soft", "ambiguous"), name = NULL) +
  scale_y_continuous(limits = c(0, 1.14), breaks = c(0, 0.5, 1)) + labs(x = NULL, y = "Fraction of sweep calls\n(diamond = hard / (hard + soft))") +
  theme_ch4(B) + small + theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "top", legend.margin = margin(0, 0, 0, 0), strip.text = element_text(size = B, face = "bold"))

# ---- D: UpSet of six-group sweep windows ----
up <- read.delim(file.path(H, "H16_six_group_patterns.tsv"), colClasses = c(pattern = "character"))
up <- up[up$cutoff == 0.9 & up$set == "any" & up$windows > 0, ]; up <- up[order(-up$windows), ]; up <- head(up, 20)
up$id <- factor(seq_len(nrow(up)))
pb <- ggplot(up, aes(id, windows)) + geom_col(fill = "grey30", width = 0.7) + geom_text(aes(label = windows), vjust = -0.3, size = TXT) +
  scale_y_continuous(expand = expansion(c(0, 0.15))) + labs(x = NULL, y = "Sweep windows") + theme_ch4(B) + small +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank())
mt <- do.call(rbind, lapply(seq_len(nrow(up)), function(i) data.frame(id = up$id[i], g = factor(GROUP_ORDER, levels = rev(GROUP_ORDER)), on = strsplit(up$pattern[i], "")[[1]] == "1")))
ln <- do.call(rbind, lapply(split(mt[mt$on, ], mt$id[mt$on]), function(x) data.frame(id = x$id[1], lo = min(as.integer(x$g)), hi = max(as.integer(x$g)))))
pm <- ggplot(mt, aes(id, g)) + geom_point(colour = "grey88", size = 1.6) + geom_segment(data = ln, aes(x = id, xend = id, y = lo, yend = hi), inherit.aes = FALSE, linewidth = 0.5, colour = "grey30") +
  geom_point(data = mt[mt$on, ], aes(colour = g), size = 1.6) + scale_colour_manual(values = GROUP, guide = "none") +
  labs(x = NULL, y = NULL) + theme_ch4(B) + small + theme(axis.text.x = element_blank(), axis.ticks = element_blank(), axis.line = element_blank())
pD <- (pb / pm) + plot_layout(heights = c(1.4, 1))

# ---- E: diPloSHIC x HaploSweep overlap (horizontal bars: diPloSHIC only | both | HaploSweep only) ----
ov <- read.delim(file.path(E, "diploshic_haplosweep_overlap.tsv")); ov <- ov[ov$haplosweep_tail == 0.05, ]; ov$g <- factor(gl[ov$group], levels = rev(GROUP_ORDER))
ob <- rbind(data.frame(g = ov$g, set = "diPloSHIC only", n = ov$diploshic_sweeps - ov$overlap), data.frame(g = ov$g, set = "Both", n = ov$overlap),
            data.frame(g = ov$g, set = "HaploSweep only", n = ov$haplosweep_sweeps - ov$overlap))
ob$set <- factor(ob$set, levels = c("HaploSweep only", "Both", "diPloSHIC only"))
ov$lab <- paste0(ov$overlap, " (exp. ", sprintf("%.1f", ov$expected), ")", ifelse(ov$p < 0.05, "*", ""))
pE <- ggplot(ob, aes(n, g, fill = set)) + geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
  geom_text(data = ob[ob$set != "Both", ], aes(label = n, colour = set), position = position_stack(vjust = 0.5), size = TXT) + scale_colour_manual(values = c("diPloSHIC only" = "white", "HaploSweep only" = "black"), guide = "none") +
  geom_text(data = ov, aes(x = diploshic_sweeps + haplosweep_sweeps - overlap + 8, y = g, label = lab), inherit.aes = FALSE, hjust = 0, size = TXT) +
  scale_fill_manual(values = c("diPloSHIC only" = "grey35", Both = "#E6AB02", "HaploSweep only" = "grey75"),
                    breaks = c("diPloSHIC only", "Both", "HaploSweep only"), name = NULL) +
  scale_x_continuous(limits = c(0, 590), expand = c(0, 0)) + labs(x = "Sweep windows (label: both, expected)", y = NULL) + theme_ch4(B) + small +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0))

# ---- F: enrichment of other signals at diPloSHIC sweep windows ----
en <- read.delim(file.path(E, "all_enrichment_at_diploshic_sweeps.tsv"), check.names = FALSE)
keep <- c("FST (high)" = 5, "PBS (high)" = 5, "XP-EHH (der vs anc)" = 5, "GEA WZA (top 1%, any PC)" = 1, "SweepFinder2 CLR (high)" = 5,
          "pi (low)" = 5, "Tajima's D (low)" = 5, "Fis (high)" = 5)  # dxy removed (11 Dec 2026, author request)
en <- en[en$statistic %in% names(keep) & en$tail_pct == keep[en$statistic], ]
lab <- c("FST (high)" = "FST", "PBS (high)" = "PBS", "XP-EHH (der vs anc)" = "XP-EHH", "GEA WZA (top 1%, any PC)" = "GEA (top 1%)",
         "SweepFinder2 CLR (high)" = "CLR", "pi (low)" = "pi (low)", "Tajima's D (low)" = "Tajima's D (low)", "Fis (high)" = "Fis")
en$s <- factor(lab[en$statistic], levels = rev(lab)); en$g <- factor(to_cf(gl[en$group]), levels = GROUP_ORDER)
en$lab <- paste0(sprintf("%.1f", en$enrichment), ifelse(SIG(en$p) == "n.s.", "", paste0("\n", SIG(en$p))))
pF <- ggplot(en, aes(g, s, fill = pmin(enrichment, 6))) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = lab, colour = enrichment > 3.5), size = TXT, lineheight = 0.8) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  scale_fill_viridis_c(option = "rocket", direction = -1, limits = c(0, 6), name = "Fold\nenrichment") +
  labs(x = NULL, y = NULL) + theme_minimal(base_size = B, base_family = "Helvetica") + small +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 40, hjust = 1), legend.key.height = unit(5, "mm"), legend.key.width = unit(2.5, "mm"))

if (!exists("NO_SAVE")) {
W <- function(p) wrap_elements(full = p)
fig <- (W(pA) / ((W(pD) | W(pC)) + plot_layout(widths = c(1.9, 1))) / ((W(pE) | W(pF)) + plot_layout(widths = c(1.15, 1)))) +
  plot_layout(heights = c(2.2, 2.4, 2.25)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10), plot.tag.position = c(0, 1.02), plot.margin = margin(10, 2, 2, 2))
ggsave(file.path(O, "figures/Fig3_sweeps.png"), fig, width = 7.5, height = 8.75, dpi = 400, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/Fig3_sweeps.pdf"), fig, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
cat("done\n")
}
