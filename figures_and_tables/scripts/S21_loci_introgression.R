# S20 Fig, supporting Results R6 (genes) and R7 (nasutus introgression into the South frontier).
# Redrawn from existing tables only (no new analyses). Panels do not repeat Fig 6 (SLD1-like, 4CL2-like loci, function map, g:SCS) or
# Fig 7 (f-branch, FST/IBD matrix, introgression x sweep overlap, local trees, composites W9/W7/W10).
# A  HSFA6b-like locus (Migut.04G034600), Coast der hard sweep window Chr_04:1.65-1.70 Mb. Tracks over the surrounding context
#    (candidate_genes_current_rules_20261205/data_v2/p03_tracks.tsv; that page is the adjacent 1.70-Mb window, so the tracks cover
#    1.45-2.00 Mb and are shown 1.45-1.95 Mb); genes in the 50-kb window (genome_gene_annotations.tsv); core SNP Chr_04:1,688,566
#    (missense p.T204M) allele frequency in the six groups from original calls and EHH of both core alleles in Coast der
#    (climate_candidate_haplotype_tables_20261111 / climate_candidate_gene_figures_20261111).
# B  Per-site (PopID) nasutus ancestry (mean individual f4-ratio) in South guttatus (s24_population_nasutus_ancestry.tsv), nasutus sites.
# C  Individual f4-ratio against distance to the nearest sampled nasutus site (s24_individual_nasutus_ancestry_geography.tsv).
# D  IBDseq tract-length distribution of tracts shared with nasutus, per guttatus x nasutus pair (ibd_fst_species_20261204,
#    ibd_ibdseq_nasutus_length_histogram.tsv, six-group design).
# E  ancestry_HMM 1-3 pulse fits: pulse time (bootstrap 95% interval) and ancestry proportion (s28_ahmm_model_comparison.tsv).
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg); library(maps)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204"); S <- file.path(F, "selection_scans")
source(file.path(O, "style/ch4_palette.R"))
B <- 8; TXT <- B / .pt   # 8 pt text in geom_text
th <- theme_ch4(B) + theme(plot.title = element_text(size = B, face = "bold"), legend.title = element_text(size = B), legend.text = element_text(size = B), axis.text = element_text(size = B), strip.text = element_text(size = B, face = "bold"))
GID <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core", south_der_node1194 = "South frontier",
         coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")
ddfill <- setNames(ifelse(grepl("frontier", GROUP_ORDER), "white", GROUP), GROUP_ORDER)

# ---------------- A: HSFA6b-like locus ----------------
s0 <- 1650000; core <- 1688566; xl <- c(1.45, 1.95)
tr <- read.delim(file.path(S, "candidate_genes_current_rules_20261205/data_v2/p03_tracks.tsv"))
SL <- c(diPloSHIC = "P(H)+P(S)", FST = "FST", PBS = "PBS", pi = "pi", tajimas_d = "Tajima's D", XPEHH = "XP-EHH", CLR = "CLR")
tr$mid <- (tr$start + tr$end) / 2; tr$stat <- factor(SL[tr$stat], levels = SL); tr$series <- factor(to_cf(tr$series), levels = GROUP_ORDER)
tr <- tr[order(tr$series, tr$mid) & tr$mid / 1e6 >= xl[1] & tr$mid / 1e6 <= xl[2], ]; tr <- tr[order(tr$series, tr$mid), ]
lab <- data.frame(stat = factor(SL, levels = SL), x = xl[1] + 0.005)
pT <- ggplot(tr, aes(mid / 1e6, value)) + annotate("rect", xmin = s0 / 1e6, xmax = (s0 + 5e4) / 1e6, ymin = -Inf, ymax = Inf, fill = "grey88") +
  geom_line(aes(colour = series, linetype = series), linewidth = 0.55) +
  geom_text(data = lab, aes(x = x, y = Inf, label = stat), inherit.aes = FALSE, hjust = 0, vjust = 1.2, size = TXT, fontface = "bold") +
  facet_wrap(~ stat, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = GROUP, name = NULL) + scale_linetype_manual(values = c("Coast core" = "solid", "Coast frontier" = "dashed"), name = NULL) +
  scale_x_continuous(limits = xl, expand = c(0, 0)) + scale_y_continuous(breaks = function(l) { r <- pretty(l, 3); r <- r[r >= l[1] & r <= l[1] + 0.72 * diff(l)]; r <- r[unique(c(1, length(r)))]; if (length(r) == 2 && diff(r) < 0.4 * diff(l)) r <- r[2]; r }, expand = expansion(c(0.08, 0.45))) +
  labs(x = "Chr_04 (Mb)", y = NULL) + th +
  theme(strip.text = element_blank(), panel.spacing = unit(0, "lines"), panel.border = element_rect(colour = "grey85", fill = NA, linewidth = 0.25),
        axis.line.y = element_blank(), legend.position = "top", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0, "pt"),
        legend.key.width = unit(0.6, "cm"))
ann <- read.delim(file.path(S, "sweep_gene_functional_annotation_20261111/results/genome_gene_annotations.tsv"))
gn <- ann[ann$chrom == "Chr_04" & ann$gene_end0 > s0 & ann$gene_start0 < s0 + 5e4, c("gene_id", "gene_start0", "gene_end0", "strand")]
gn$s <- pmax(gn$gene_start0, s0); gn$e <- pmin(gn$gene_end0, s0 + 5e4); gn$foc <- gn$gene_id == "Migut.04G034600"
gn$lab <- ifelse(gn$foc, "HSFA6b-like", sub("Migut\\.04G0", "", gn$gene_id)); gn$mid <- (gn$s + gn$e) / 2
half <- nchar(gn$lab) * 1500 / 2; gn$l <- pmin(gn$s, gn$mid - half); gn$r <- pmax(gn$e, gn$mid + half); ends <- c(); gn$row <- NA
for (j in order(gn$s)) { k <- which(ends < gn$l[j] - 400)[1]; if (is.na(k)) { ends <- c(ends, gn$r[j]); k <- length(ends) } else ends[k] <- gn$r[j]; gn$row[j] <- k }
gn$y <- -1.35 * gn$row; gn$x0 <- ifelse(gn$strand == "-", gn$e, gn$s); gn$x1 <- ifelse(gn$strand == "-", gn$s, gn$e)
pG <- ggplot(gn) + annotate("segment", x = core / 1e3, xend = core / 1e3, y = -0.9, yend = gn$y[gn$foc] + 0.25, linetype = "dotted", linewidth = 0.35) +
  geom_segment(aes(x = x0 / 1e3, xend = x1 / 1e3, y = y, yend = y, colour = foc), linewidth = 0.9, arrow = arrow(length = unit(0.05, "in"), angle = 25, type = "closed")) +
  geom_text(aes(x = pmin(pmax(mid, s0 + half), s0 + 5e4 - half) / 1e3, y = y - 0.45, label = lab, colour = foc, fontface = ifelse(foc, "bold", "plain")), size = TXT) +
  scale_colour_manual(values = c(`TRUE` = "#B8860B", `FALSE` = "grey40"), guide = "none") +
  scale_x_continuous(limits = c(s0, s0 + 5e4) / 1e3, breaks = seq(1650, 1690, 10), expand = c(0.01, 0)) + scale_y_continuous(limits = c(min(gn$y) - 0.85, -0.9)) +
  labs(x = "Sweep window, Chr_04 (kb)", y = NULL) + coord_cartesian(clip = "off") + th +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank())
fq <- read.delim(file.path(S, "climate_candidate_gene_figures_20261111/results/six_group_allele_frequencies.tsv"))
fq <- fq[fq$gene_id == "Migut.04G034600", ]; fq$group <- factor(to_cf(GID[fq$group]), levels = GROUP_ORDER)
pF <- ggplot(fq, aes(group, frequency, colour = group, fill = group)) + geom_col(width = 0.65, linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", frequency)), vjust = -0.35, size = TXT, colour = "grey20") +
  scale_fill_manual(values = ddfill, guide = "none") + scale_colour_manual(values = GROUP, guide = "none") +
  scale_y_continuous(limits = c(0, 0.8), breaks = c(0, 0.25, 0.5, 0.75)) + labs(x = NULL, y = "Frequency of the A allele\n(missense Thr204Met)") + th +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))
eh <- read.delim(file.path(S, "climate_candidate_haplotype_tables_20261111/cases/006_Migut.04G034600/EHH_decay.tsv"))
eh <- eh[eh$group == "der" & eh$marker_set == "all_retained_pair_phase_sites", ]
eh$allele <- ifelse(eh$is_focal_enriched_state == "True", sprintf("A (n = %d)", max(eh$core_haplotypes[eh$is_focal_enriched_state == "True"])),
                    sprintf("G (n = %d)", max(eh$core_haplotypes[eh$is_focal_enriched_state != "True"])))
eh <- eh[order(eh$allele, eh$distance_bp), ]
pE <- ggplot(eh, aes(distance_bp / 1e3, EHH, colour = allele)) + geom_line(linewidth = 0.55) +
  scale_colour_manual(values = setNames(c(GROUP[["Coast frontier"]], "grey55"), sort(unique(eh$allele))), name = NULL) +
  coord_cartesian(xlim = c(-25, 25)) + scale_y_continuous(breaks = c(0, 0.5, 1)) + labs(x = "kb from core SNP", y = "EHH (Coast frontier)") + th +
  theme(legend.position = "inside", legend.position.inside = c(1, 1.04), legend.justification = c(1, 1), legend.background = element_blank(),
        legend.key.size = unit(0.3, "cm"))

# ---------------- B, C: individual nasutus ancestry ----------------
IN <- file.path(S, "species_level_introgression_20261113/results")
pop <- read.delim(file.path(IN, "s24_population_nasutus_ancestry.tsv")); nas <- read.delim(file.path(IN, "s22_nasutus_sites.tsv"))
ind <- read.delim(file.path(IN, "s24_individual_nasutus_ancestry_geography.tsv"))
ind$grp <- ifelse(ind$focal_group %in% names(GID), GID[ind$focal_group], "other South")
pop$grp <- factor(ifelse(pop$group == "other South", "other South", to_cf(pop$group)), levels = c("South core", "South frontier", "other South"))
st <- map_data("state"); mx <- c(-124.8, -104.5); my <- c(29.5, 42.3)
pB <- ggplot() + geom_polygon(data = st, aes(long, lat, group = group), fill = "grey96", colour = "grey75", linewidth = .2) +
  geom_point(data = pop[order(pop$grp == "other South", decreasing = TRUE), ], aes(lon, lat, fill = pmax(mean_f4, 0), shape = grp, size = n), colour = "grey25", stroke = .3) +
  geom_point(data = nas, aes(lon, lat), shape = 4, size = 1.2, stroke = 0.6, colour = "black") +
  coord_quickmap(xlim = mx, ylim = my, expand = FALSE) +
  scale_fill_viridis_c(option = "rocket", direction = -1, limits = c(0, 0.55), name = "M. nasutus\nf4-ratio") +
  scale_shape_manual(values = c("South core" = 22, "South frontier" = 24, "other South" = 21), name = NULL) +
  scale_size_area(max_size = 3.2, guide = "none") + guides(shape = guide_legend(override.aes = list(size = 2.4, fill = "grey70"))) +
  labs(x = NULL, y = NULL) + th + theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
  panel.border = element_rect(colour = "grey60", fill = NA, linewidth = .3), legend.key.height = unit(0.35, "cm"), legend.spacing.y = unit(1, "pt"), plot.margin = margin(16, 20, 4, 6))
rho <- cor.test(ind$nasutus_f4_ratio, ind$km_to_nasutus, method = "spearman", exact = FALSE)
med <- tapply(ind$nasutus_f4_ratio, ind$grp, median); mw <- wilcox.test(ind$nasutus_f4_ratio[ind$grp == "South frontier"], ind$nasutus_f4_ratio[ind$grp == "South core"])
cat(sprintf("rho = %.2f (p = %.1e), medians frontier %.3f core %.3f other %.3f, MW p = %.3f, n = %d\n", rho$estimate, rho$p.value, med["South frontier"], med["South core"], med["other South"], mw$p.value, nrow(ind)))
ind$grp <- factor(ind$grp, levels = c("other South", "South core", "South frontier")); ind <- ind[order(ind$grp), ]
pC <- ggplot(ind, aes(km_to_nasutus + 1, nasutus_f4_ratio)) + geom_hline(yintercept = 0, linewidth = .25, colour = "grey60") +
  geom_point(aes(colour = grp, fill = grp, shape = grp), size = 1.5, stroke = .45) +
  scale_colour_manual(values = c("other South" = "grey60", "South core" = GROUP[["South core"]], "South frontier" = GROUP[["South frontier"]]), name = NULL) +
  scale_fill_manual(values = c("other South" = "grey85", "South core" = GROUP[["South core"]], "South frontier" = "white"), name = NULL) +
  scale_shape_manual(values = c("other South" = 21, "South core" = 22, "South frontier" = 24), name = NULL) +
  annotate("text", x = Inf, y = Inf, hjust = 1.02, vjust = 1.3, size = TXT,
           label = sprintf("Spearman rho = %.2f\nmedian frontier %.3f, core %.3f", rho$estimate, med["South frontier"], med["South core"])) +
  scale_x_continuous(trans = "log10", breaks = c(1, 10, 100, 1000), labels = c("1", "10", "100", "1,000")) +
  labs(x = "km to nearest M. nasutus site + 1", y = "M. nasutus f4-ratio") + th +
  theme(legend.position = "inside", legend.position.inside = c(0.01, 0.01), legend.justification = c(0, 0), legend.background = element_blank(),
        legend.key.size = unit(0.3, "cm"))

# ---------------- D: IBD tract lengths with nasutus ----------------
hb <- read.delim(file.path(F, "selection_scans/ibd_fst_species_20261204/results/ibd_ibdseq_nasutus_length_histogram.tsv"))
hb <- hb[hb$design == "B_six_groups" & hb$group %in% c(names(c(north_anc = 1, north_der = 1, south_anc = 1, south_der = 1, coast_anc = 1, coast_der = 1)), "other_gutS"), ]
GN6 <- c(north_anc = "North core", north_der = "North frontier", south_anc = "South core", south_der = "South frontier", coast_anc = "Coast core", coast_der = "Coast frontier", other_gutS = "other South")
hb$g <- factor(GN6[hb$group], levels = c(GROUP_ORDER, "other South")); hb$mid <- sqrt(hb$bin_lo * hb$bin_hi); hb <- hb[hb$segments_per_pair > 0, ]
pD <- ggplot(hb, aes(mid, segments_per_pair, colour = g, linetype = g)) +
  annotate("rect", xmin = 0.25, xmax = 1.25, ymin = 1e-4, ymax = Inf, fill = "grey92") + geom_line(linewidth = 0.55) +
  annotate("text", x = sqrt(0.25 * 1.25), y = Inf, vjust = 1.3, label = "1-5 cM-eq", size = TXT) +
  scale_colour_manual(values = c(GROUP, "other South" = "grey55"), name = NULL) +
  scale_linetype_manual(values = c("North core" = "solid", "North frontier" = "dashed", "South core" = "solid", "South frontier" = "dashed", "Coast core" = "solid",
                                   "Coast frontier" = "dashed", "other South" = "dotted"), name = NULL) +
  scale_x_log10(breaks = c(0.001, 0.01, 0.1, 1, 10), labels = c("0.001", "0.01", "0.1", "1", "10")) +
  scale_y_log10(breaks = c(1e-3, 1e-1, 10), labels = c("0.001", "0.1", "10")) +
  labs(x = "IBD tract length with M. nasutus (Mb)", y = "Tracts per pair") + coord_cartesian(ylim = c(5e-4, 30)) + th +
  theme(legend.key.width = unit(0.55, "cm"), legend.key.height = unit(0.3, "cm"))

# ---------------- E: ancestry_HMM pulses ----------------
ah <- read.delim(file.path(IN, "s28_ahmm_model_comparison.tsv"))
pl <- do.call(rbind, lapply(seq_len(nrow(ah)), function(i) do.call(rbind, lapply(1:3, function(k) {
  t <- ah[i, paste0("pulse", k, "_time")]; if (is.na(t)) return(NULL)
  data.frame(set = ah$set[i], model = sub("pulse", "", ah$model[i]), t = t, p = ah[i, paste0("pulse", k, "_prop")],
             lo = ah[i, paste0("pulse", k, "_time_lo")], hi = ah[i, paste0("pulse", k, "_time_hi")], nb = ah$n_bootstraps[i]) }))))
pl$set <- factor(c(South_der = "South frontier", South_anc = "South core", South_other = "other South")[pl$set], levels = c("South core", "South frontier", "other South"))
pl$model <- factor(paste(pl$model, ifelse(pl$model == "1", "pulse", "pulses")), levels = c("1 pulse", "2 pulses", "3 pulses"))
pE2 <- ggplot(pl, aes(t, p, colour = set, fill = set, shape = set)) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4, na.rm = TRUE) + geom_point(size = 1.9, stroke = 0.5) +
  facet_wrap(~ model, nrow = 1) +
  scale_colour_manual(values = c("South core" = GROUP[["South core"]], "South frontier" = GROUP[["South frontier"]], "other South" = "grey45"), name = NULL) +
  scale_fill_manual(values = c("South core" = GROUP[["South core"]], "South frontier" = "white", "other South" = "grey80"), name = NULL) +
  scale_shape_manual(values = c("South core" = 22, "South frontier" = 24, "other South" = 21), name = NULL) +
  scale_x_log10(breaks = c(10, 1e3, 1e5), labels = c("10", "1k", "100k")) +
  scale_y_continuous(limits = c(0, 0.105), breaks = c(0, 0.05, 0.1)) +
  labs(x = "Pulse time (generations ago)", y = "Pulse ancestry proportion") + th + theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0))

# ---------------- assemble ----------------
W <- function(p) wrap_elements(full = p)
rowA <- W((((pT / pG) + plot_layout(heights = c(5.2, 1.5))) | (pF / pE)) + plot_layout(widths = c(2.1, 1)))
rowB <- (W(pB) | W(pC)) + plot_layout(widths = c(1.1, 1))
rowC <- (W(pD) | W(pE2)) + plot_layout(widths = c(1, 1.35))
fig <- (rowA / rowB / rowC) + plot_layout(heights = c(3.9, 2.4, 2.3)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10))
ggsave(file.path(O, "figures/S21_Fig_loci_introgression.png"), fig, width = 7.5, height = 8.75, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/S21_Fig_loci_introgression.pdf"), fig, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
cat("done\n")
