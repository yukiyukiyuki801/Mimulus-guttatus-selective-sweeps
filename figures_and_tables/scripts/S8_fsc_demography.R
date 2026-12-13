# S8 Fig, the two-population FSC histories used for the SLiM simulations (split out of S5 7 Dec 2026).
# A FSC point histories drawn as diploid Ne through time with values, and migration rate per epoch below.
# B Bootstrap distributions of every FSC parameter: 100 conditional 1-Mb block-bootstrap refits per pair
#   (fsc_*/results/bootstrap_joint_estimates.tsv; the bootstrap vector selected after native rescoring), point estimate = dashed line.
#   Ne shown diploid (haploid copies / 2). Coast NROOT was held at its point value in the bootstrap refits (no spread). Numbers: S Table.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
source(file.path(O, "style/ch4_palette.R"))
B <- 8; grid <- theme(panel.grid.major = element_line(colour = "grey92", linewidth = 0.25))
txt8 <- theme(axis.text = element_text(size = B), legend.text = element_text(size = B), legend.title = element_text(size = B), strip.text = element_text(size = B))
# ---- C: FSC histories used for the SLiM simulations, drawn as Ne through time (7 Dec 2026, user: epochs must be readable) ----
# Template (fsc_north_corrected_fourfold_20261107/design/models/{IM,SC}_N3/north.tpl): N are haploid copies (plotted / 2 = diploid).
# Going back in time: anc NA0 (0-TA1) -> NA1 (TA1-TA2) -> NA2 (TA2-TSPLIT); der ND0 -> ND1 (TD1) -> ND2 (TD2-TSPLIT); NROOT after TSPLIT.
# Migration matrix 0 (MA_YOUNG, MD_YOUNG) from 0 to TMCHANGE, matrix 1 (MA_OLD, MD_OLD) TMCHANGE to TSPLIT; SC only: no flow TFLOW-TSPLIT.
# MA = forward migrants into the ancestral group, MD = into the derived group (per generation). Point estimates; CIs in S Table.
fs <- c(North = "fsc_north_reoptimization_20261109", South = "fsc_south_reoptimization_20261110", Coast = "fsc_coast_fourfold_N3_20261110")
md <- c(North = "IM_N3", Coast = "IM_N3", South = "SC_N3")
fc <- do.call(rbind, lapply(names(fs), function(p) { x <- read.delim(file.path(F, fs[[p]], "results/bootstrap_conditional_intervals.tsv")); x$pair <- p; x }))
pv <- function(p, k) fc$point_estimate[fc$pair == p & fc$parameter == k]
TMAX <- 3e6; kfmt <- function(v) ifelse(v >= 1e6, sprintf("%.1fM", v / 1e6), ifelse(v >= 1e3, sprintf("%.0fk", v / 1e3), sprintf("%.0f", v)))
plab <- setNames(sprintf("%s (%s)", names(fs), md[names(fs)]), names(fs))   # point values removed from the figure (in S Table), 8 Dec 2026
seg <- do.call(rbind, lapply(names(fs), function(p) {
  ts <- pv(p, "TSPLIT")
  rbind(data.frame(pair = p, who = paste(p, "core"), t0 = c(1, pv(p, "TA1"), pv(p, "TA2")), t1 = c(pv(p, "TA1"), pv(p, "TA2"), ts), Ne = c(pv(p, "NA0"), pv(p, "NA1"), pv(p, "NA2")) / 2),
        data.frame(pair = p, who = paste(p, "frontier"), t0 = c(1, pv(p, "TD1"), pv(p, "TD2")), t1 = c(pv(p, "TD1"), pv(p, "TD2"), ts), Ne = c(pv(p, "ND0"), pv(p, "ND1"), pv(p, "ND2")) / 2),
        data.frame(pair = p, who = paste(p, "root"), t0 = ts, t1 = TMAX, Ne = pv(p, "NROOT") / 2)) }))
seg$t0 <- pmax(seg$t0, 1)
stp <- do.call(rbind, lapply(split(seg, seg$who), function(z) { z <- z[order(z$t0), ]; data.frame(pair = z$pair[1], who = z$who[1], x = as.vector(rbind(z$t0, z$t1)), y = rep(z$Ne, each = 2)) }))
seg$xm <- sqrt(seg$t0 * seg$t1); seg$lab <- kfmt(seg$Ne)
seg$pairf <- factor(plab[seg$pair], levels = plab); stp$pairf <- factor(plab[stp$pair], levels = plab)
spl <- data.frame(pairf = factor(plab, levels = plab), ts = sapply(names(fs), pv, "TSPLIT"))
RT <- paste(names(fs), "root"); colC <- c(GROUP, setNames(rep("grey45", 3), RT)); ltyC <- c(setNames(ifelse(grepl("frontier", GROUP_ORDER), "22", "solid"), GROUP_ORDER), setNames(rep("solid", 3), RT))
seg$side <- ifelse(grepl("frontier", seg$who), -1, 1)
xg <- scale_x_log10(breaks = 10^(0:6), labels = c("1", "10", "100", "1k", "10k", "100k", "1M"), limits = c(1, TMAX), expand = c(0.01, 0))
pC <- ggplot(stp, aes(x, y, colour = who, linetype = who, group = who)) + geom_vline(data = spl, aes(xintercept = ts), linetype = "dotted", colour = "grey40", linewidth = 0.3) +
  geom_line(linewidth = 0.6) +
  facet_wrap(~ pairf, ncol = 3) + scale_colour_manual(values = colC, guide = "none") + scale_linetype_manual(values = ltyC, guide = "none") + xg +
  scale_y_log10(breaks = 10^(2:7), labels = c("100", "1k", "10k", "100k", "1M", "10M")) +
  labs(x = NULL, y = "Diploid Ne (FSC)") + theme_ch4(B) + grid + txt8 + theme(strip.text = element_text(size = B), axis.text.x = element_blank(), plot.margin = margin(2, 4, 0, 4))
mg <- do.call(rbind, lapply(names(fs), function(p) { ts <- pv(p, "TSPLIT"); tm <- pv(p, "TMCHANGE"); tf <- if (md[[p]] == "SC_N3") pv(p, "TFLOW") else ts
  out <- rbind(data.frame(dir = "into core", t0 = c(1, tm), t1 = c(tm, tf), m = c(pv(p, "MA_YOUNG"), pv(p, "MA_OLD"))),
               data.frame(dir = "into frontier", t0 = c(1, tm), t1 = c(tm, tf), m = c(pv(p, "MD_YOUNG"), pv(p, "MD_OLD"))))
  if (tf < ts) out <- rbind(out, data.frame(dir = c("into core", "into frontier"), t0 = tf, t1 = ts, m = 0))
  out$pair <- p; out }))
mg$pairf <- factor(plab[mg$pair], levels = plab)
rng <- function(a, b) sprintf("%s-%s", kfmt(round(a)), kfmt(round(b)))
mt <- do.call(rbind, lapply(split(mg, list(mg$pair, mg$dir), drop = TRUE), function(z) { z <- z[order(z$t0), ]
  data.frame(pairf = z$pairf[1], dir = z$dir[1], txt = paste0(ifelse(z$dir[1] == "into core", "Into core: ", "Into frontier: "),
    paste(sprintf("%s (%s)", ifelse(z$m == 0, "none", sub("e-0?", "e-", sprintf("%.1e", z$m))), rng(ifelse(z$t0 <= 1, 0, z$t0), z$t1)), collapse = ", "))) }))
mt$txt <- gsub("), ", "),\n    ", mt$txt, fixed = TRUE)   # one epoch per line
mt <- do.call(rbind, lapply(split(mt, mt$pairf, drop = TRUE), function(z) data.frame(pairf = z$pairf[1], txt = paste(z$txt[order(z$dir)], collapse = "\n"))))
pCm <- ggplot(mt) + geom_text(aes(x = 0, y = 1, label = txt), hjust = 0, vjust = 1, lineheight = 0.95, size = B / 2.845, family = "Helvetica") + facet_wrap(~ pairf, ncol = 3) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  labs(x = NULL, y = NULL, caption = "Migration rate per generation (forward), with the generations ago over which it applies") + theme_void(base_size = B, base_family = "Helvetica") +
  theme(strip.text = element_blank(), plot.caption = element_text(hjust = 0, size = B), plot.margin = margin(0, 4, 0, 40))
pC <- pC + labs(x = "Generations ago (1 generation = 1 year)") + theme(axis.text.x = element_text())


# ---- B: bootstrap distributions ----
bj <- do.call(rbind, lapply(names(fs), function(p) { x <- read.delim(file.path(F, fs[[p]], "results/bootstrap_joint_estimates.tsv"))
  k <- intersect(names(x), c(fc$parameter)); data.frame(pair = p, parameter = rep(k, each = nrow(x)), value = unlist(x[k], use.names = FALSE)) }))
PL <- c(NA0 = "Core Ne,\nrecent", NA1 = "Core Ne,\nmiddle", NA2 = "Core Ne,\noldest", ND0 = "Frontier Ne,\nrecent", ND1 = "Frontier Ne,\nmiddle",
        ND2 = "Frontier Ne,\noldest", NROOT = "Root Ne\n", TA1 = "Core\n1st change", TA2 = "Core\n2nd change", TD1 = "Frontier\n1st change",
        TD2 = "Frontier\n2nd change", TMCHANGE = "Migration\nchange", TFLOW = "South:\nflow starts", TSPLIT = "Split time\n",
        MA_YOUNG = "m into core,\nrecent", MA_OLD = "m into core,\nolder", MD_YOUNG = "m into frontier,\nrecent", MD_OLD = "m into frontier,\nolder")
isN <- grepl("^N", bj$parameter); bj$value[isN] <- bj$value[isN] / 2
fc$pt <- ifelse(grepl("^N", fc$parameter), fc$point_estimate / 2, fc$point_estimate)
bj$param <- factor(PL[bj$parameter], levels = PL); fc$param <- factor(PL[fc$parameter], levels = PL)
bj$pair <- factor(bj$pair, levels = names(fs)); fc$pair <- factor(fc$pair, levels = names(fs))
var_ok <- aggregate(value ~ pair + param, bj, function(v) sd(log10(v)) > 1e-6); names(var_ok)[3] <- "ok"
bjv <- merge(bj, var_ok); bjv <- bjv[bjv$ok, ]
pB <- ggplot(bjv, aes(value, colour = pair, fill = pair)) + geom_density(alpha = 0.25, linewidth = 0.4, adjust = 1.2) +
  geom_vline(data = fc[!is.na(fc$param), ], aes(xintercept = pt, colour = pair), linetype = "22", linewidth = 0.4, show.legend = FALSE) +
  facet_wrap(~ param, ncol = 6, scales = "free") + scale_x_log10(breaks = scales::breaks_log(n = 3), labels = function(v) sub("e\\+?0?", "e", format(v, digits = 1, scientific = TRUE)), guide = guide_axis(check.overlap = TRUE)) +
  scale_colour_manual(values = CLADE, name = NULL) + scale_fill_manual(values = CLADE, name = NULL) +
  labs(x = "Value (Ne diploid; times in generations ago; m per generation, forward), log scale", y = "Density (100 bootstrap refits)",
       subtitle = "Bootstrap distributions of every FSC parameter (dashed = point estimate; Coast root Ne fixed in the refits)") +
  theme_ch4(B) + txt8 + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text.x = element_text(size = B),
    legend.position = "top", plot.subtitle = element_text(size = B), panel.spacing.x = unit(0.45, "cm"), plot.margin = margin(2, 8, 2, 2))
pAA <- pC + labs(subtitle = "FSC point histories used for the SLiM simulations (core solid, frontier dashed, root grey; dotted = split)") +
  theme(plot.subtitle = element_text(size = B))   # point Ne / split / migration values removed (numbers in S Table), 8 Dec 2026
p <- (pAA / pB) + plot_layout(heights = c(0.75, 1)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10, family = "Helvetica"))
ggsave(file.path(O, "figures/S8_Fig_fsc_demography.png"), p, width = 7.5, height = 8.75, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/S8_Fig_fsc_demography.pdf"), p, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
cat("done\n")
