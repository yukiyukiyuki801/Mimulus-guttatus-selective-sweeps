#!/usr/bin/env Rscript
# slide figures under the current reporting rules.
# (1) H19: diPloSHIC sweep windows per group (50-kb targets, SNP-poor removed = H6 keep_primary; P(hard)+P(soft) >= 0.9;
#     3-fold rule: hard if P(hard) >= 3 P(soft), soft if the reverse, else ambiguous). Counts and hard share H/(H+S).
# (2) H18: GEA-outlier enrichment (observed / circular-shift expected) for diPloSHIC, HaploSweep WZA top 1% / 5%, and their union.
# Run: module load R/4.4.1-foss-2022b; Rscript software/h19_slide_figures.R
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(ragg)})
W <- '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112'
lab <- c(north_anc_node672='North anc', north_der_node968='North der', south_anc_node1145_noSCH='South anc',
         south_der_node1194='South der', coast_anc_node997='Coast anc', coast_der_node1057='Coast der')
cl <- function(g) factor(sub(' .*', '', g), levels = c('North', 'South', 'Coast'))
save <- function(p, name, w, h) {
  ggsave(file.path(W, 'figures', paste0(name, '.png')), p, width = w, height = h, dpi = 250, device = agg_png, bg = 'white')
  grDevices::pdf(file.path(W, 'figures', paste0(name, '.pdf')), width = w, height = h, family = 'Helvetica', useDingbats = FALSE); print(p); invisible(dev.off()) }
# ---- (1) diPloSHIC counts
S <- read.delim(file.path(W, 'results/H6_targets_with_SNP_counts.tsv'))
S <- S[S$keep_primary %in% c(TRUE, 'True') & S$prob_hard + S$prob_soft >= .9, ]
S$type <- ifelse(S$prob_hard >= 3 * S$prob_soft, 'hard', ifelse(S$prob_soft >= 3 * S$prob_hard, 'soft', 'ambiguous'))
N <- as.data.frame(table(group = S$group, type = S$type)); N$g <- factor(lab[as.character(N$group)], levels = lab)
N$type <- factor(N$type, levels = c('ambiguous', 'soft', 'hard')); N$clade <- cl(as.character(N$g))
H <- aggregate(Freq ~ g + clade, N, sum); hs <- with(N, tapply(Freq * (type == 'hard'), g, sum) / tapply(Freq * (type != 'ambiguous'), g, sum))
H$share <- hs[as.character(H$g)]; H$role <- ifelse(grepl('anc', H$g), 'ancestral', 'derived')
write.table(merge(reshape(N[, c('g', 'type', 'Freq')], idvar = 'g', timevar = 'type', direction = 'wide'), H[, c('g', 'share')]),
            file.path(W, 'results/H19_diploshic_current_rules_counts.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
cols <- c(hard = '#B2182B', soft = '#2166AC', ambiguous = 'grey70')
a <- ggplot(N, aes(sub('.* ', '', g), Freq, fill = type)) + geom_col(width = .7) + facet_wrap(~clade, nrow = 1) +
  geom_text(data = H, aes(sub('.* ', '', g), Freq, label = Freq), inherit.aes = FALSE, vjust = -.4, size = 3.6) +
  scale_fill_manual(values = cols, breaks = c('hard', 'soft', 'ambiguous'), name = NULL) + scale_y_continuous(expand = expansion(c(0, .08))) +
  labs(x = NULL, y = 'Sweep windows (support >= 0.9)', title = 'A  diPloSHIC sweep windows') + theme_classic(base_size = 12) +
  theme(strip.background = element_blank(), strip.text = element_text(face = 'bold'), legend.position = 'top')
b <- ggplot(H, aes(sub('.* ', '', g), share, fill = role)) + geom_col(width = .6) + facet_wrap(~clade, nrow = 1) +
  geom_text(aes(label = sprintf('%.2f', share)), vjust = -.4, size = 3.6) + scale_fill_manual(values = c(ancestral = 'grey35', derived = 'grey70'), guide = 'none') +
  scale_y_continuous(limits = c(0, 1.08), breaks = seq(0, 1, .25)) + labs(x = NULL, y = 'Hard share H / (H + S)', title = 'B  Hard share among typed windows') +
  theme_classic(base_size = 12) + theme(strip.background = element_blank(), strip.text = element_text(face = 'bold'))
save(a | b, 'H19_diploshic_current_rules_counts', 11, 4.4)
# ---- (2) GEA enrichment
G <- read.delim(file.path(W, 'results/H18_GEA_overlap_diploshic_haplosweep.tsv'))
G <- G[G$sweep_set %in% c('diPloSHIC', 'HaploSweep_top1', 'HaploSweep_top5', 'union_top1', 'union_top5'), ]
G$set <- factor(c(diPloSHIC = 'diPloSHIC', HaploSweep_top1 = 'HaploSweep top 1%', HaploSweep_top5 = 'HaploSweep top 5%',
                  union_top1 = 'Union (top 1%)', union_top5 = 'Union (top 5%)')[G$sweep_set],
                levels = c('diPloSHIC', 'HaploSweep top 1%', 'HaploSweep top 5%', 'Union (top 1%)', 'Union (top 5%)'))
G$g <- factor(lab[G$group], levels = lab); G$star <- ifelse(G$p_enrichment < .001, '***', ifelse(G$p_enrichment < .01, '**', ifelse(G$p_enrichment < .05, '*', '')))
G$lab <- sprintf('%d/%d', G$overlap, G$sweep_windows)
p <- ggplot(G, aes(set, ratio, fill = set)) + geom_hline(yintercept = 1, linetype = 2, colour = 'grey40') + geom_col(width = .75) +
  geom_text(aes(label = star), vjust = -.3, size = 4.5) + geom_text(aes(y = 0, label = lab), vjust = 1.4, size = 2.7, colour = 'grey20') +
  facet_wrap(~g, nrow = 1) + scale_fill_manual(values = c('#1B7837', '#C2A5CF', '#762A83', '#FDB863', '#E66101'), name = NULL) +
  scale_y_continuous(expand = expansion(c(.1, .1))) + labs(x = NULL, y = 'GEA outliers: observed / expected',
  caption = 'Labels: GEA-outlier windows / sweep windows. Expected from 10,000 chromosome-wise circular shifts. * p < 0.05, ** p < 0.01, *** p < 0.001') +
  theme_classic(base_size = 12) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), strip.background = element_blank(),
                                         strip.text = element_text(face = 'bold'), legend.position = 'top')
save(p, 'H18_GEA_overlap_diploshic_haplosweep', 12, 4.6)
cat('done\n')
