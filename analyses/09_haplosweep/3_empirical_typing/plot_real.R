#!/usr/bin/env Rscript
# figures of HaploSweep real-data typing (results/SNP_summary.tsv) and comparison with diPloSHIC.
# A: significant SNPs (P(iHSL) < 0.01) typed hard / soft / ambiguous / untypable (shared 3-fold vote rule).
# B: hard share H/(H+S): HaploSweep significant SNPs vs diPloSHIC sweep windows (support >= 0.9, 3-fold rule, SNP-poor removed;
#    hardsoft_colonization_hypotheses_20261112/results/H19_diploshic_current_rules_counts.tsv).
# Run: module load R/4.4.1-foss-2022b; Rscript software/plot_real.R
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(ragg)})
D <- '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/haplosweep_empirical_typing_20261126'; dir.create(file.path(D, 'figures'), showWarnings = FALSE)
lab <- c(north_anc_node672='North anc', north_der_node968='North der', south_anc_node1145_noSCH='South anc',
         south_der_node1194='South der', coast_anc_node997='Coast anc', coast_der_node1057='Coast der')
S <- read.delim(file.path(D, 'results/SNP_summary.tsv')); S$g <- factor(lab[S$group], levels = lab)
L <- do.call(rbind, lapply(c('hard', 'soft', 'ambiguous', 'untypable'), function(t) data.frame(g = S$g, type = t, n = S[[t]])))
L$type <- factor(L$type, levels = c('untypable', 'ambiguous', 'soft', 'hard')); L$clade <- factor(sub(' .*', '', L$g), levels = c('North', 'South', 'Coast'))
cols <- c(hard = '#B2182B', soft = '#2166AC', ambiguous = 'grey55', untypable = 'grey80')
a <- ggplot(L, aes(sub('.* ', '', g), n / 1000, fill = type)) + geom_col(width = .7) + facet_wrap(~clade, nrow = 1) +
  scale_fill_manual(values = cols, breaks = c('hard', 'soft', 'ambiguous', 'untypable'), name = NULL) + scale_y_continuous(expand = expansion(c(0, .05))) +
  labs(x = NULL, y = 'Significant SNPs (thousands)', title = 'A  HaploSweep: significant SNPs by type') + theme_classic(base_size = 12) +
  theme(strip.background = element_blank(), strip.text = element_text(face = 'bold'), legend.position = 'top')
Hd <- read.delim('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112/results/H19_diploshic_current_rules_counts.tsv')
B <- rbind(data.frame(g = S$g, share = S$hard / (S$hard + S$soft), method = 'HaploSweep (SNPs)'),
           data.frame(g = factor(Hd$g, levels = lab), share = Hd$share, method = 'diPloSHIC (windows)'))
B$clade <- factor(sub(' .*', '', B$g), levels = c('North', 'South', 'Coast')); B$role <- sub('.* ', '', B$g)
write.table(B, file.path(D, 'results/hard_share_haplosweep_vs_diploshic.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
b <- ggplot(B, aes(role, share, fill = method)) + geom_col(position = position_dodge(.75), width = .7) +
  geom_text(aes(label = sprintf('%.2f', share)), position = position_dodge(.75), vjust = -.4, size = 3.3) + facet_wrap(~clade, nrow = 1) +
  scale_fill_manual(values = c('diPloSHIC (windows)' = '#1B7837', 'HaploSweep (SNPs)' = '#762A83'), name = NULL) +
  scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, .25)) + labs(x = NULL, y = 'Hard share H / (H + S)', title = 'B  Hard share: both methods') +
  theme_classic(base_size = 12) + theme(strip.background = element_blank(), strip.text = element_text(face = 'bold'), legend.position = 'top')
p <- a | b
ggsave(file.path(D, 'figures/haplosweep_real_typing_vs_diploshic.png'), p, width = 11.5, height = 4.6, dpi = 250, device = agg_png, bg = 'white')
grDevices::pdf(file.path(D, 'figures/haplosweep_real_typing_vs_diploshic.pdf'), width = 11.5, height = 4.6, family = 'Helvetica', useDingbats = FALSE); print(p); invisible(dev.off())
cat('done\n')
