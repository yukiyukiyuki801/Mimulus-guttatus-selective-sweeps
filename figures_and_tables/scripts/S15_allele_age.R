# S12 Fig (was S9 before 7 Dec renumbering), allele age and selection strength in current sweep windows.
# Current windows: keep_primary, P(H)+P(S) >= 0.9, 3-fold type. Markers: native top-1 iSAFE, dated derived allele = focal-enriched
# allele, unique mutations once per group (selection_scans/q2_clues2_current_windows_20261205/results).
# A Relate median age and 95% interval of each marker, ranked, against the pair's FSC split point (dashed) and bootstrap 95% CI (band).
# B interval rule vs the FSC split CI: pre / post / ambiguous fractions; black tick = false-post rate (post calls expected if every
#   allele were pre-split, from Q7b simulations).
# C CLUES2 two-epoch s per fitted marker, recent (0-20,000) and older (20,000-50,000 generations); bar = median.
# D Q7b simulations (relate_age_recovery_presplit_20261123/results/q7b_runs.tsv): Relate median age vs true age of the selected
#   SNP, real-data settings; E calls by true origin per focal group (q7b_true_origin_by_group.tsv).
# F (added 7 Dec 2026) CLUES2 posterior-mean derived-allele frequency through time (AIC-selected fit per marker; existing trajectory
#   runs clues2_north_isafe_recent_trajectories_20261108, clues2_{coast,south}_isafe_recent_20261111, results/all_frequency_summaries.tsv.gz),
#   restricted to the current-rule windows of CLUES2_current_windows_markers.tsv (estimable markers; joined by group + chrom + position) and
#   typed by the 3-fold rule (hard / soft; ambiguous windows not drawn). Faint lines = individual markers; line + ribbon = class median and IQR
#   across markers. Generation 0 = observed conditioning frequency.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204"); S <- file.path(F, "selection_scans")
source(file.path(O, "style/ch4_palette.R")); B <- 8
D <- file.path(S, "q2_clues2_current_windows_20261205/results")
cl <- c(north = "North", south = "South", coast = "Coast"); xg <- theme(axis.text.x = element_text(angle = 40, hjust = 1))
gfac <- function(x) factor(to_cf(x), levels = GROUP_ORDER)
theme_ch4_base <- theme_ch4; theme_ch4 <- function(base = 9) theme_ch4_base(base) + theme(axis.text = element_text(size = base), legend.text = element_text(size = base), strip.text = element_text(size = base, face = "bold"))
CALL <- c(pre = "#4D4D4D", ambiguous = "#D9D9D9", post = "#E6AB02")
ylog <- scale_y_log10(breaks = 10^(3:7), labels = c("1k", "10k", "100k", "1M", "10M"))

# ---- A ----
m <- read.delim(file.path(D, "Q2_current_windows_markers.tsv"))
m <- m[m$marker_recipe == "native_default_top1_iSAFE" & m$central_sweep_score >= 0.9, ]
m <- m[!duplicated(m[, c("pair", "target", "unique_mutation_id")]), ]
m$g <- gfac(paste(cl[m$pair], m$target))
m <- do.call(rbind, lapply(split(m, m$g, drop = TRUE), function(d) { d <- d[order(d$age_median), ]; d$rk <- seq_len(nrow(d)) / nrow(d); d }))
m$type3 <- factor(m$type3, levels = c("hard", "soft", "ambiguous"))
spl <- unique(m[, c("g", "split_point", "split_lower95", "split_upper95")])
nl <- aggregate(rk ~ g, m, length); nl$lab <- paste0("n = ", nl$rk)
pA <- ggplot(m, aes(rk, age_median)) +
  geom_rect(data = spl, aes(xmin = -Inf, xmax = Inf, ymin = split_lower95, ymax = split_upper95), inherit.aes = FALSE, fill = "grey85") +
  geom_hline(data = spl, aes(yintercept = split_point), linetype = "dashed", linewidth = 0.3) +
  geom_linerange(aes(ymin = age_lower95, ymax = age_upper95, colour = type3), linewidth = 0.25, alpha = 0.7) +
  geom_point(aes(colour = type3), size = 0.5) + facet_wrap(~ g, nrow = 2, dir = "v") +
  geom_text(data = nl, aes(x = 0.02, y = 2e6, label = lab), inherit.aes = FALSE, hjust = 0, size = B / .pt) +
  scale_colour_manual(values = c(hard = SWEEP[["hard"]], soft = SWEEP[["soft"]], ambiguous = "#636363"), name = "Window type") +
  ylog + coord_cartesian(ylim = c(1e3, 5e6)) + scale_x_continuous(breaks = c(0, 0.5, 1)) +
  labs(x = "Marker rank (fraction)", y = "Relate age, generations\n(median, 95% interval)") + theme_ch4(B) +
  theme(legend.position = "top", strip.text = element_text(size = B))

# ---- B ----
S2 <- read.delim(file.path(D, "Q2_current_windows_summary.tsv"))
S2 <- S2[S2$support_cutoff == 0.9 & S2$type == "all" & S2$recipe == "native_default_top1_iSAFE", ]
fp <- do.call(rbind, lapply(c("anc", "der"), function(l) data.frame(g = paste(cl[S2$pair], c(anc = "core", der = "frontier")[[l]]), fp = S2[[paste0(l, "_false_post_rate")]])))
fp$g <- gfac(fp$g)
cb <- as.data.frame(prop.table(table(m$g, m$interval_assignment), 1)); names(cb) <- c("g", "call", "f")
cb$g <- gfac(cb$g); cb$call <- factor(cb$call, levels = c("pre", "ambiguous", "post"))
pB <- ggplot(cb, aes(g, f, fill = call)) + geom_col(width = 0.7, colour = "grey40", linewidth = 0.15) +
  geom_errorbar(data = fp, aes(x = g, ymin = fp, ymax = fp), inherit.aes = FALSE, width = 0.8, linewidth = 0.6) +
  scale_fill_manual(values = CALL, name = "vs FSC split (line = false-post rate)") + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  labs(x = NULL, y = "Fraction of markers") + theme_ch4(B) + xg + theme(legend.position = "top", legend.direction = "horizontal", legend.title.position = "top")

# ---- C ----
M <- read.delim(file.path(D, "CLUES2_current_windows_markers.tsv")); M <- M[M$estimable %in% c(TRUE, "True"), ]
M$g <- gfac(paste(cl[M$pair], M$target))
# C now shows both epochs of the two-epoch model (author question, 11 Dec 2026): recent = 0-20,000, older = 20,000-50,000 generations ago
ML <- rbind(data.frame(g = M$g, ep = "0-20,000", s = M$s_recent), data.frame(g = M$g, ep = "20,000-50,000", s = M$s_older))
ML$ep <- factor(ML$ep, levels = c("20,000-50,000", "0-20,000"))
pC <- ggplot(ML, aes(g, s, colour = g, shape = ep, group = ep)) + geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_point(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.75, seed = 1), size = 0.5, alpha = 0.55) +
  stat_summary(fun = median, geom = "crossbar", width = 0.35, colour = "black", linewidth = 0.3, position = position_dodge(width = 0.75)) +
  scale_shape_manual(values = c("20,000-50,000" = 1, "0-20,000" = 16), name = "Generations ago") +
  scale_colour_manual(values = GROUP, guide = "none") + labs(x = NULL, y = "CLUES2 s\n(two-epoch model)") + theme_ch4(B) + xg +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0)) + guides(shape = guide_legend(override.aes = list(size = 1.5, alpha = 1))) +
  coord_cartesian(ylim = c(-0.01, 0.03))

# ---- D ----
q <- read.delim(file.path(S, "relate_age_recovery_presplit_20261123/results/q7b_runs.tsv"))
q <- q[q$dated %in% c(TRUE, "True") & is.finite(q$age_med) & q$true_age > 0, ]
q$true_origin <- factor(q$true_origin, levels = c("pre", "post"), labels = c("true pre-split", "true post-split"))
pD <- ggplot(q, aes(true_age, age_med, colour = true_origin)) + geom_abline(slope = 1, intercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_point(size = 0.5, alpha = 0.6) + scale_colour_manual(values = c("true pre-split" = "#4D4D4D", "true post-split" = "#E6AB02"), name = NULL) +
  scale_x_log10(breaks = 10^(2:7), labels = c("100", "1k", "10k", "100k", "1M", "10M")) +
  scale_y_log10(breaks = 10^(3:7), labels = c("1k", "10k", "100k", "1M", "10M")) +
  labs(x = "True age (generations)", y = "Relate median age") + theme_ch4(B) + theme(legend.position = "top", legend.direction = "vertical")

# ---- E ----
t <- read.delim(file.path(S, "relate_age_recovery_presplit_20261123/results/q7b_true_origin_by_group.tsv"))
te <- do.call(rbind, lapply(c("pre", "ambiguous", "post"), function(k) data.frame(g = gfac(paste(cl[t$pair], t$focal)),
  truth = paste0("true ", t$true_origin, "-split"), call = k, f = t[[k]])))
te$call <- factor(te$call, levels = c("pre", "ambiguous", "post")); te$truth <- factor(te$truth, levels = c("true pre-split", "true post-split"))
pE <- ggplot(te, aes(g, f, fill = call)) + geom_col(width = 0.7, colour = "grey40", linewidth = 0.15) + facet_wrap(~ truth) +
  scale_fill_manual(values = CALL, guide = "none") + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  labs(x = NULL, y = "Simulated: fraction called") + theme_ch4(B) + xg

# ---- F ----
TR <- c(north = "clues2_north_isafe_recent_trajectories_20261108", coast = "clues2_coast_isafe_recent_20261111", south = "clues2_south_isafe_recent_20261111")
Mt <- M[M$type %in% c("hard", "soft"), ]
tr <- do.call(rbind, lapply(names(TR), function(pp) {
  ms <- read.delim(file.path(S, TR[[pp]], "results/trajectory_marker_summary.tsv"))
  fr <- read.delim(gzfile(file.path(S, TR[[pp]], "results/all_frequency_summaries.tsv.gz")))
  ms$key <- paste(pp, ms$target, ms$chrom, ms$position1); mt <- Mt[Mt$pair == pp, ]; mt$key <- paste(pp, mt$target, mt$chrom, mt$position1)
  stopifnot(all(mt$key %in% ms$key)); ms <- ms[ms$key %in% mt$key, ]
  fr <- fr[fr$case_id %in% ms$case_id & fr$generations_ago %% 50 == 0, c("case_id", "generations_ago", "mean")]
  fr$type <- mt$type[match(ms$key[match(fr$case_id, ms$case_id)], mt$key)]
  fr$g <- paste(cl[pp], ms$target[match(fr$case_id, ms$case_id)]); fr$id <- paste(pp, fr$case_id); fr }))
tr$g <- gfac(tr$g); tr$type <- factor(tr$type, levels = c("hard", "soft"))
tq <- aggregate(mean ~ g + type + generations_ago, tr, function(x) c(med = median(x), lo = quantile(x, 0.25), hi = quantile(x, 0.75)))
tq <- data.frame(tq[, 1:3], tq$mean); names(tq)[4:6] <- c("med", "lo", "hi")
tn <- aggregate(id ~ g + type, unique(tr[, c("g", "type", "id")]), length)
tn <- aggregate(id ~ g, tn, function(x) x[1]); tn <- do.call(rbind, lapply(levels(tr$g), function(gg) { a <- unique(tr[tr$g == gg, c("type", "id")])
  data.frame(g = gg, lab = sprintf("hard %d, soft %d", sum(a$type == "hard"), sum(a$type == "soft"))) })); tn$g <- gfac(tn$g)
pF <- ggplot(tr, aes(generations_ago / 1000, mean)) +
  geom_line(aes(group = id, colour = type), alpha = 0.15, linewidth = 0.2) +
  geom_ribbon(data = tq, aes(x = generations_ago / 1000, ymin = lo, ymax = hi, fill = type), inherit.aes = FALSE, alpha = 0.3) +
  geom_line(data = tq, aes(x = generations_ago / 1000, y = med, colour = type), linewidth = 0.7) +
  facet_wrap(~ g, nrow = 1, drop = FALSE, labeller = as_labeller(setNames(paste0(tn$g, "\n", tn$lab), as.character(tn$g)))) + scale_x_reverse(breaks = c(50, 25, 0)) + scale_y_continuous(breaks = c(0, 0.5, 1), limits = c(0, 1.02)) +
  scale_colour_manual(values = c(hard = SWEEP[["hard"]], soft = SWEEP[["soft"]]), name = "Window type (3-fold rule)") +
  scale_fill_manual(values = c(hard = SWEEP[["hard"]], soft = SWEEP[["soft"]]), name = "Window type (3-fold rule)") +
  labs(x = "Thousand generations ago (CLUES2 horizon 50,000)", y = "Derived allele freq.\n(posterior mean)") +
  theme_ch4(B) + theme(legend.position = "top", strip.text = element_text(size = B, lineheight = 0.95), panel.spacing = unit(0.3, "cm"))

top <- pA + labs(tag = "A")
mid <- ((pB + labs(tag = "B")) | (pC + labs(tag = "C"))) + plot_layout(widths = c(1, 1.1))
bot <- ((pD + labs(tag = "D")) | (pE + labs(tag = "E"))) + plot_layout(widths = c(0.8, 1.3))
p <- top / mid / bot / (pF + labs(tag = "F")) + plot_layout(heights = c(1.35, 0.95, 0.95, 0.85)) & theme(plot.tag = element_text(face = "bold", size = 11))
OUTD <- Sys.getenv("OUTD", file.path(O, "figures")); ggsave(file.path(OUTD, "S15_Fig_allele_age.png"), p, width = 7.5, height = 8.75, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(OUTD, "S15_Fig_allele_age.pdf"), p, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
print(table(m$g, m$interval_assignment)); print(tn); print(table(unique(tr[, c("g", "type", "id")])[, c("g", "type")])); cat("done\n")
