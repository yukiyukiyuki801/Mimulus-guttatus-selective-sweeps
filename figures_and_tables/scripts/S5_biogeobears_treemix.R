# S2 Fig "Phylogeny, biogeography and TreeMix". Reads outputs read-only.
# A  22-clade dated tree (MCMCtree posterior medians, Ma) with BioGeoBEARS max 1 area, DIVALIKE+J (DEC+J and BAYAREALIKE+J tie, lnL -21.393) range-probability
#    pies at every internal node, 95% node-age intervals (grey bars), tip regions; map of the A-D regions (same as S4 Fig D, user allowed).
# B  BSM: event counts per stochastic map (100 maps; founder, vicariance, subset sympatry, narrow sympatry; anagenetic events were 0) and
#    mean founder (jump) dispersals from -> to.
# C  TreeMix, 23 guttatus lineages + Porch root (86,030 4-fold LD-pruned SNPs): fixed m = 0 topology run, m = 1-15, 10 runs each.
#    Left: variance explained f (per run) and Evanno delta m; right: best-likelihood m = 5 tree with migration edges.
# Run: module load R/4.4.1-foss-2022b; Rscript software/S5_biogeobears_treemix.R
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R")); source(file.path(O, "software/biogeo_helpers.R"))
B <- 8
TM0 <- file.path(F, "treemix_23lineages_plusporch_rooted"); TM <- file.path(F, "treemix_23lineages_plusporch_rooted_fixed_m0")

# ---- A ----
b <- read_bgb()
pA <- bgb_tree(b, W = 4.3, H = 3.2, r = 0.065, base = B) + theme(legend.position = "none")
pAm <- region_map(B) + theme(legend.position = "right", legend.text = element_text(size = B), legend.key.size = unit(0.28, "cm"),
                             legend.margin = margin(0, 0, 0, 2))
stl <- data.frame(state = c("A+D", "C+D"), x = 1, y = c(1.6, 1))
pAk <- ggplot(stl, aes(x, y, fill = state)) + geom_tile(width = 0.4, height = 0.4) + geom_text(aes(x = 1.35, label = paste0(state, " (both regions)")), hjust = 0, size = B / 2.845) +
  scale_fill_manual(values = STATE_COL, guide = "none") + coord_fixed(xlim = c(0.7, 6), ylim = c(0.7, 2.1)) + theme_void() +
  labs(title = "Two-area states") + theme(plot.title = element_text(size = B, family = "Helvetica"))

# ---- B: BSM ----
ev <- read.delim(file.path(BGB, "bsm_100/event_counts_per_map.tsv"))
evl <- data.frame(event = rep(c("Founder (jump)", "Vicariance", "Subset sympatry", "Narrow sympatry"), each = nrow(ev)),
                  n = c(ev$j, ev$v, ev$s, ev$y))
evl$event <- factor(evl$event, levels = c("Narrow sympatry", "Founder (jump)", "Subset sympatry", "Vicariance"))
evm <- aggregate(n ~ event, evl, function(x) c(m = mean(x), s = sd(x))); evm <- data.frame(event = evm$event, m = evm$n[, 1], s = evm$n[, 2])
pB1 <- ggplot(evl, aes(event, n)) + geom_jitter(width = 0.25, height = 0.15, size = 0.35, colour = "grey60", alpha = 0.6) +
  geom_pointrange(data = evm, aes(y = m, ymin = m - s, ymax = m + s), colour = "black", size = 0.25, linewidth = 0.4) +
  labs(x = NULL, y = "Events per stochastic map") + theme_ch4(B) + theme(axis.text.x = element_text(angle = 30, hjust = 1), plot.margin = margin(16, 4, 4, 26)) +
  annotate("text", x = 4.4, y = 15.5, label = "Range expansion, contraction,\nswitching: 0 in all 100 maps", hjust = 1, vjust = 1, size = B / 2.845, lineheight = 0.9)
fd <- read.delim(file.path(BGB, "bsm_100/founder_counts_fromto_means.tsv"), check.names = FALSE); rownames(fd) <- fd[, 1]; fd <- fd[, -1]
fdl <- expand.grid(from = rownames(fd), to = colnames(fd), stringsAsFactors = FALSE); fdl$n <- mapply(function(a, b) fd[a, b], fdl$from, fdl$to)
fdl$lab <- ifelse(fdl$from == fdl$to, "", sprintf("%.2f", fdl$n)); fdl$n[fdl$from == fdl$to] <- NA
pB2 <- ggplot(fdl, aes(to, from, fill = n)) + geom_tile(colour = "white", linewidth = 0.4) + geom_text(aes(label = lab, colour = n > 1), size = B / 2.845) +
  scale_fill_viridis_c(option = "rocket", direction = -1, limits = c(0, 2.5), na.value = "grey92", name = "Mean\nfounder\nevents") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none", na.value = "black") + scale_y_discrete(limits = rev) +
  labs(x = "To region", y = "From region") + coord_fixed() + theme_ch4(B) + theme(axis.line = element_blank(), legend.key.height = unit(0.4, "cm"), legend.key.width = unit(0.25, "cm"))

# ---- C: TreeMix ----
getf <- function(stem) {
  d <- as.matrix(read.table(gzfile(paste0(stem, ".cov.gz")), header = TRUE, row.names = 1, check.names = FALSE))
  d2 <- as.matrix(read.table(gzfile(paste0(stem, ".modelcov.gz")), header = TRUE, row.names = 1, check.names = FALSE))
  o <- sort(rownames(d)); d <- d[o, o]; d2 <- d2[o, o]; u <- upper.tri(d)
  1 - var(d[u] - d2[u]) / var(d[u])                     # Pickrell & Pritchard 2012 / OptM fraction of variance explained
}
runs <- read.delim(file.path(TM, "summary/treemix_fixed_m0_all_valid_runs.tsv"))
m0 <- list.files(file.path(TM0, "results/m0"), full.names = TRUE)
m0s <- sapply(m0, function(d) sub("\\.llik$", "", list.files(d, pattern = "\\.llik$", full.names = TRUE)))
fr <- rbind(data.frame(m = 0, stem = unname(m0s)), data.frame(m = runs$m, stem = runs$outprefix))
fr$f <- sapply(fr$stem, getf)
write.table(fr, file.path(O, "results/S2_treemix_variance_explained_per_run.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ev2 <- read.delim(file.path(TM, "summary/optm_evanno.tsv"), check.names = FALSE)
fm <- aggregate(f ~ m, fr, mean)
MSEL <- 5
pC1 <- ggplot(fr, aes(m, f)) + geom_hline(yintercept = c(0.998), linetype = "dotted", colour = "grey50", linewidth = 0.3) +
  geom_vline(xintercept = MSEL, colour = "grey80", linewidth = 2.2) +
  geom_jitter(width = 0.12, height = 0, size = 0.4, colour = "grey55") + geom_line(data = fm, linewidth = 0.4) + geom_point(data = fm, size = 1) +
  annotate("text", x = 15, y = 0.998, label = "0.998", vjust = 1.4, hjust = 1, size = B / 2.845, colour = "grey40") +
  scale_x_continuous(breaks = seq(0, 15, 3)) + scale_y_continuous(limits = c(NA, 1.0)) +
  labs(x = "Migration edges (m)", y = "Variance explained (f)") + theme_ch4(B) + theme(plot.margin = margin(16, 4, 2, 4))
pC2 <- ggplot(ev2[!is.na(ev2$Deltam), ], aes(m, Deltam)) + geom_vline(xintercept = MSEL, colour = "grey80", linewidth = 2.2) +
  geom_line(linewidth = 0.4) + geom_point(size = 1) + scale_x_continuous(breaks = seq(0, 15, 3), limits = c(0, 15)) +
  labs(x = "Migration edges (m)", y = expression(Delta*m~"(Evanno)")) + theme_ch4(B)

best <- read.delim(file.path(TM, "summary/treemix_fixed_m0_best_run_by_m.tsv")); stem <- best$outprefix[best$m == MSEL]
vt <- read.table(gzfile(paste0(stem, ".vertices.gz")), fill = TRUE, col.names = paste0("V", 1:11), colClasses = c(V1 = "character"))[, 1:5]
names(vt) <- c("id", "name", "root", "mig", "tip")
ed <- read.table(gzfile(paste0(stem, ".edges.gz")), col.names = c("from", "to", "len", "w", "type", "a", "b"), colClasses = c(from = "character", to = "character"))
te <- ed[ed$type == "NOT_MIG", ]; me <- ed[ed$type == "MIG", ]
kids <- split(te$to, te$from); lens <- setNames(te$len, paste(te$from, te$to))
root <- vt$id[vt$root == "ROOT"]
ntip <- function(v) if (is.null(kids[[v]])) 1 else sum(sapply(kids[[v]], ntip))
X <- c(); Y <- c(); yc <- 0; par <- c()
walk <- function(v, x) {
  X[v] <<- x; ch <- kids[[v]]
  if (is.null(ch)) { yc <<- yc + 1; Y[v] <<- yc; return(invisible()) }
  ch <- ch[order(sapply(ch, ntip), decreasing = FALSE)]
  for (c in ch) { par[c] <<- v; walk(c, x + lens[paste(v, c)]) }
  Y[v] <<- mean(Y[ch])
}
walk(root, 0)
seg <- data.frame(x = X[par[names(par)]], xend = X[names(par)], y = Y[names(par)], yend = Y[names(par)])
vseg <- do.call(rbind, lapply(names(kids), function(v) data.frame(x = X[v], xend = X[v], y = min(Y[kids[[v]]]), yend = max(Y[kids[[v]]]))))
tl <- vt[vt$tip == "TIP", ]; tl$x <- X[tl$id]; tl$y <- Y[tl$id]
tl$clade <- ifelse(tl$name == "Porch", "Porch", CLADE_OF(tl$name)); tl$short <- sub("_node", " ", tl$name); tl$short <- sub("S_stony", "S stony", tl$short)
ma <- data.frame(x = X[me$from], y = Y[me$from], xend = (X[par[me$to]] + X[me$to]) / 2, yend = Y[me$to], w = me$w)
mx <- max(tl$x)
pC3 <- ggplot() + geom_segment(data = seg, aes(x, y, xend = xend, yend = yend), linewidth = 0.3, colour = "grey30") +
  geom_segment(data = vseg, aes(x, y, xend = xend, yend = yend), linewidth = 0.3, colour = "grey30") +
  geom_curve(data = ma, aes(x, y, xend = xend, yend = yend, colour = w), curvature = -0.15, linewidth = 0.55,
             arrow = arrow(length = unit(1.4, "mm"), type = "closed")) +
  geom_label(data = tl, aes(x + mx * 0.012, y, label = short), hjust = 0, size = B / 2.845, colour = c(CLADE, Porch = "black")[tl$clade],
             fill = "white", label.size = 0, label.padding = unit(0.5, "pt"), family = "Helvetica") +
  scale_colour_gradient(low = "#FDBE85", high = "#A63603", limits = c(0, 0.5), name = "Migration\nweight") +
  scale_x_continuous(limits = c(0, mx * 1.28), expand = c(0, 0), breaks = seq(0, 0.08, 0.02)) + scale_y_continuous(expand = c(0.02, 0.02)) +
  labs(x = "Drift parameter", y = NULL, subtitle = sprintf("Best-likelihood tree, m = %d (lnL = %.1f, f = %.3f)", MSEL, best$final_lnL[best$m == MSEL],
                                                               fr$f[fr$stem == stem])) +
  theme_ch4(B) + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(), plot.subtitle = element_text(size = B),
                       legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0), legend.key.height = unit(0.3, "cm"),
                       legend.key.width = unit(0.25, "cm"))

W <- function(p) wrap_elements(full = p)
# A-D region map shown next to the tree (user, 7 Dec 2026: allowed to repeat S4 Fig D here); W/H in bgb_tree match this panel so pies are round
rowA <- (W(pA) | W(pAm)) + plot_layout(widths = c(1.45, 1))
rowB <- (W(pB1) | W(pB2)) + plot_layout(widths = c(1.2, 1))
rowC <- (W((pC1 / pC2) + plot_layout(heights = c(1.5, 1))) | W(pC3)) + plot_layout(widths = c(1, 1.6))
fig <- (rowA / rowB / rowC) + plot_layout(heights = c(1.55, 0.85, 1.45)) + plot_annotation(tag_levels = list(c("A", "", "B", "", "C", ""))) &
  theme(plot.tag = element_text(face = "bold", size = 10, family = "Helvetica", hjust = 0, vjust = 1), plot.tag.position = c(0, 1), plot.margin = margin(14, 4, 4, 10))
ggsave(file.path(O, "figures/S5_Fig_biogeobears_treemix.png"), fig, width = 7.5, height = 8.75, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/S5_Fig_biogeobears_treemix.pdf"), fig, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
cat("TreeMix best m", MSEL, stem, "\n"); print(fm)
