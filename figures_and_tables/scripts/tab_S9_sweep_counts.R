source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
# sweep counts per group under each typing rule, diPloSHIC and HaploSweep.
# Sources:
#   selection_scans/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv (diPloSHIC 50-kb targets:
#     argmax class, P(hard), P(soft), within-group segregating SNPs, callable fraction, keep_primary = SNP filter)
#   selection_scans/haplosweep_empirical_typing_20261126/results/SNP_summary.tsv and window_summary.tsv (HaploSweep)
# Checks against the numbers in the figures: results/S7_hard_share_by_rule_used.tsv (S12 Fig A, software/S12_thresholds.R),
#   H19_diploshic_current_rules_counts.tsv (Fig 3C diPloSHIC bars), window_summary.tsv WZA 5% (Fig 3C HaploSweep bars).
SS <- file.path(F, "selection_scans")
h <- read.delim(file.path(SS, "hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv"))
h$keep <- h$keep_primary %in% c(TRUE, "True"); h$P <- h$prob_hard + h$prob_soft
# exact (Clopper-Pearson) interval, as in results/S7_hard_share_by_rule_used.tsv (binomtest exact in the retabulation script)
wil <- function(x, n) if (n == 0) c(NA, NA) else as.numeric(binom.test(x, n)$conf.int)
rules <- list(
  "Five-class argmax, no score cut-off" = function(d) list(h = d$predicted_class == "hard", s = d$predicted_class == "soft", a = NULL),
  "P(hard)+P(soft) >= 0.7, larger score" = function(d) { k <- d$P >= 0.7; list(h = k & d$prob_hard > d$prob_soft, s = k & d$prob_soft > d$prob_hard, a = k & d$prob_hard == d$prob_soft) },
  "P(hard)+P(soft) >= 0.9, larger score" = function(d) { k <- d$P >= 0.9; list(h = k & d$prob_hard > d$prob_soft, s = k & d$prob_soft > d$prob_hard, a = k & d$prob_hard == d$prob_soft) },
  "P(hard)+P(soft) >= 0.7, 3-fold rule" = function(d) { k <- d$P >= 0.7; hh <- k & d$prob_hard >= 3 * d$prob_soft; ss <- k & d$prob_soft >= 3 * d$prob_hard; list(h = hh, s = ss, a = k & !hh & !ss) },
  "P(hard)+P(soft) >= 0.9, 3-fold rule" = function(d) { k <- d$P >= 0.9; hh <- k & d$prob_hard >= 3 * d$prob_soft; ss <- k & d$prob_soft >= 3 * d$prob_hard; list(h = hh, s = ss, a = k & !hh & !ss) })
rows <- list()
for (g in names(GL)) for (filt in c(FALSE, TRUE)) for (rn in names(rules)) {
  d <- h[h$group == g & (!filt | h$keep), ]; r <- rules[[rn]](d)
  nh <- sum(r$h); ns <- sum(r$s); na <- if (is.null(r$a)) NA else sum(r$a); ci <- wil(nh, nh + ns)
  rows[[length(rows) + 1]] <- data.frame(Group = GL[[g]], Method = "diPloSHIC", Rule = rn, `SNP-poor targets removed` = ifelse(filt, "yes", "no"),
    Unit = "50-kb targets", `Eligible units` = nrow(d), Hard = nh, Soft = ns, Ambiguous = na, Untypable = NA,
    `Hard share` = nh / (nh + ns), `Hard share 95% CI low` = ci[1], `Hard share 95% CI high` = ci[2], check.names = FALSE)
}
# ---- HaploSweep ----
hs <- read.delim(file.path(SS, "haplosweep_empirical_typing_20261126/results/SNP_summary.tsv"))
for (i in seq_len(nrow(hs))) { x <- hs[i, ]; ci <- wil(x$hard, x$hard + x$soft)
  rows[[length(rows) + 1]] <- data.frame(Group = GL[[x$group]], Method = "HaploSweep", Rule = "Significant SNPs, P(iHSL) < 0.01, 3-fold rule on votes",
    `SNP-poor targets removed` = "not applicable", Unit = "significant SNPs", `Eligible units` = x$hard + x$soft + x$ambiguous + x$untypable,
    Hard = x$hard, Soft = x$soft, Ambiguous = x$ambiguous, Untypable = x$untypable, `Hard share` = x$hard / (x$hard + x$soft),
    `Hard share 95% CI low` = ci[1], `Hard share 95% CI high` = ci[2], check.names = FALSE) }
ws <- read.delim(file.path(SS, "haplosweep_empirical_typing_20261126/results/window_summary.tsv"))
for (i in seq_len(nrow(ws))) { x <- ws[i, ]; ci <- wil(x$hard, x$hard + x$soft)
  rows[[length(rows) + 1]] <- data.frame(Group = GL[[x$group]], Method = "HaploSweep",
    Rule = sprintf("WZA top %d%% windows, summed vote support >= 0.75 hard / <= 0.25 soft", round(100 * x$WZA)),
    `SNP-poor targets removed` = "yes", Unit = "50-kb targets", `Eligible units` = x$windows, Hard = x$hard, Soft = x$soft, Ambiguous = x$ambig,
    Untypable = x$detected - x$hard - x$soft - x$ambig, `Hard share` = x$hard / (x$hard + x$soft),
    `Hard share 95% CI low` = ci[1], `Hard share 95% CI high` = ci[2], check.names = FALSE) }
tab <- do.call(rbind, rows)
tab$Group <- factor(tab$Group, levels = GL); tab <- tab[order(tab$Group, tab$Method == "HaploSweep"), ]; tab$Group <- as.character(tab$Group)
# ---- checks against the figure tables ----
s7 <- read.delim(file.path(O, "results/S7_hard_share_by_rule_used.tsv"))
map <- c(a_argmax_nofilter = "Five-class argmax, no score cut-off|no", b_argmax_filter = "Five-class argmax, no score cut-off|yes",
         c0_P0.7_3fold_nofilter = "P(hard)+P(soft) >= 0.7, 3-fold rule|no", c_P0.7_3fold_filter = "P(hard)+P(soft) >= 0.7, 3-fold rule|yes",
         d0_P0.9_3fold_nofilter = "P(hard)+P(soft) >= 0.9, 3-fold rule|no", d_P0.9_3fold_filter = "P(hard)+P(soft) >= 0.9, 3-fold rule|yes")
gs <- c("North anc" = "North core", "North der" = "North frontier", "South anc" = "South core", "South der" = "South frontier", "Coast anc" = "Coast core", "Coast der" = "Coast frontier")
for (i in seq_len(nrow(s7))) { k <- strsplit(map[[s7$rule[i]]], "\\|")[[1]]
  m <- tab[tab$Group == gs[[s7$label[i]]] & tab$Rule == k[1] & tab$`SNP-poor targets removed` == k[2], ]
  stopifnot(nrow(m) == 1, m$Hard == s7$hard[i], m$Soft == s7$soft[i], m$`Eligible units` == s7$eligible_targets[i],
            is.na(s7$ambiguous[i]) || m$Ambiguous == s7$ambiguous[i], abs(m$`Hard share 95% CI low` - s7$ci_low[i]) < 1e-6) }
h19 <- read.delim(file.path(SS, "hardsoft_colonization_hypotheses_20261112/results/H19_diploshic_current_rules_counts.tsv"))
for (i in seq_len(nrow(h19))) { m <- tab[tab$Group == gs[[h19$g[i]]] & tab$Rule == "P(hard)+P(soft) >= 0.9, 3-fold rule" & tab$`SNP-poor targets removed` == "yes", ]
  stopifnot(m$Hard == h19$Freq.hard[i], m$Soft == h19$Freq.soft[i], m$Ambiguous == h19$Freq.ambiguous[i]) }
for (v in c("Hard share", "Hard share 95% CI low", "Hard share 95% CI high")) tab[[v]] <- round(tab[[v]], 3)
stopifnot(nrow(tab) == 6 * (10 + 3))
# summary layout: one row per method / rule / filter, one cell per group: hard / soft / ambiguous; hard share (95% CI)
# hard shares already plotted (S12 Fig A: the six argmax / 3-fold diPloSHIC rules; Fig 3C: HaploSweep WZA top 5%) are not repeated
plotted <- paste(tab$Rule, tab$`SNP-poor targets removed`) %in% sub("\\|", " ", unname(map)) | grepl("WZA top 5%|Significant SNPs", tab$Rule)
cnt <- sprintf("%d / %d / %s", tab$Hard, tab$Soft, ifelse(is.na(tab$Ambiguous), "-", tab$Ambiguous))
cnt <- ifelse(is.na(tab$Untypable), cnt, paste0(cnt, " / ", tab$Untypable))
tab$cell <- ifelse(plotted, cnt, sprintf("%s; %s (%s-%s)", cnt,
  formatC(tab$`Hard share`, format = "f", digits = 2), formatC(tab$`Hard share 95% CI low`, format = "f", digits = 2),
  formatC(tab$`Hard share 95% CI high`, format = "f", digits = 2)))
tab$rk <- paste(tab$Method, tab$Rule, tab$`SNP-poor targets removed`, tab$Unit, sep = "|")
rk <- unique(tab$rk)
wide <- do.call(rbind, lapply(rk, function(k) { x <- tab[tab$rk == k, ]; s <- strsplit(k, "\\|")[[1]]
  r <- data.frame(Method = s[1], Rule = s[2], `SNP-poor targets removed` = s[3], Unit = s[4],
    `Eligible units (range over groups)` = paste(range(x$`Eligible units`), collapse = "-"), check.names = FALSE)
  for (g in GL) { y <- x[x$Group == g, ]; stopifnot(nrow(y) == 1); r[[g]] <- y$cell }
  r }))
main <- wide$Method == "diPloSHIC" & wide$Rule == "P(hard)+P(soft) >= 0.9, 3-fold rule" & wide$`SNP-poor targets removed` == "yes"
wide <- rbind(wide[main, ], wide[!main, ]); stopifnot(nrow(wide) == 13)
write_tab(wide, "T_sweep_counts", "<NUM> Table. Hard and soft sweep counts per group under each typing rule, for diPloSHIC and HaploSweep.",
  c("diPloSHIC: 50-kb targets (550-kb feature context). 'Five-class argmax' = the class with the highest probability among hard, soft, linked hard, linked soft and neutral, without a score cut-off (no ambiguous class).",
    "'Larger score': targets with P(hard)+P(soft) at or above the cut-off typed by whichever of P(hard) and P(soft) is larger. '3-fold rule': hard if P(hard) >= 3 P(soft), soft if P(soft) >= 3 P(hard), otherwise ambiguous.",
    "SNP-poor targets removed: targets with < 200 within-group segregating SNPs or < 30% callable sequence are dropped. The main reporting rule is P(hard)+P(soft) >= 0.9, 3-fold rule, SNP-poor targets removed.",
    "HaploSweep: significant SNPs have P(iHSL) < 0.01 and are typed by the 3-fold rule on the votes of the 200 nearest Mimulus partial-sweep reference points (untypable = no reference typing available). Windows: WZA on P(iHSL) over the filtered 50-kb targets, top 5% (main rule, used in Fig 3) or top 1% (stricter sensitivity) of WZA, typed by summed vote support over significant typed SNPs (hard >= 0.75, soft <= 0.25, otherwise ambiguous; untypable = no significant typed SNP).",
    "Each group cell: hard / soft / ambiguous counts (- = no ambiguous class), followed by untypable for HaploSweep; for rules whose proportions of hard sweeps are not plotted, then the proportion of hard sweeps, hard / (hard + soft) with exact (Clopper-Pearson) 95% interval. Proportions of hard sweeps under the argmax and 3-fold diPloSHIC rules are plotted in S12 Fig A, of HaploSweep WZA top 5% in Fig 3C and of HaploSweep significant SNPs in S11 Fig D. Fig 3D counts all top-5% HaploSweep windows, including untypable ones. The first row is the main reporting rule. Eligible units = all targets scored (diPloSHIC, HaploSweep windows) or all significant SNPs (HaploSweep SNPs).",
    "Counts are classifier calls, not validated sweep numbers; neighbouring targets and linked SNPs are not independent."))
cat("T_sweep_counts", dim(wide), "\n")
