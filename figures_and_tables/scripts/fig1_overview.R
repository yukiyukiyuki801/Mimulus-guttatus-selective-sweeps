# overview figure (plan Fig 1), PLOS Biology width 7.5 in. No design schematic (user).
# A  per-sample ML tree of the 662 guttatus (IQ-TREE, 4-fold LD-pruned SNPs, rooted with Porch then Porch dropped; 5 contaminants removed)
#    with branches coloured by the three clades (iqtree_three_clade), and beside each tip: TESS3 K = 3 ancestry bar, six focal groups strip,
#    clade strip (after Xiao et al. 2023 PNAS Fig 1A).
# B  TESS3 K = 3 ancestry surface (descriptive interpolation; colour = ancestry-weighted mix of the clade colours), sampling sites as points,
#    six focal groups' sites outlined in group colours.
# C  PCA of the 662 samples (plink2, same SNPs): all samples in light clade colours, six groups in group colours.
# D  FEEMS migration surface (662 guttatus, lambda = 100 / lambda_q = 1e4 chosen by leave-one-node-out CV, 0.5-degree grid): edge weight relative to the mean (log10).
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg); library(ape); library(ggtree); library(sf); library(rnaturalearth)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
TS <- file.path(F, "population_structure/tess3_k3_fastmixture_comparison_20261108"); FE <- file.path(F, "population_structure/feems_662_cv_20261208/results")   # 10 Dec 2026: 662 plants, CV-selected lambda 100 / lambda_q 1e4 (was 667, fixed lambda 20)
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R"))   # >= 8 pt text (8 Dec 2026)
GROUP[c("North core", "South core", "Coast core")] <- c("#2C7FD6", "#E3342A", "#1E9E48")   # Fig 1 only: brighter ancestral-group colours (user: default anc too dark)
B <- 8
small <- small8
gl <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core",
        south_der_node1194 = "South frontier", coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")
ind <- read.delim(file.path(TS, "results/TESS3_K3_individual_ancestry_aligned.tsv"))
ind$clade <- c(northern = "North", southern = "South", coastal = "Coast")[ind$iqtree_three_clade]
pm <- read.delim(file.path(F, "selection_scans/six_focal_groups/samples/final_six_focal_groups.popmap.tsv"), header = FALSE, col.names = c("BAM", "group"))
ind$g <- gl[pm$group[match(ind$BAM, pm$BAM)]]
KC <- c(C01 = CLADE[["South"]], C02 = CLADE[["North"]], C03 = CLADE[["Coast"]])   # TESS3 components: C01 South, C02 North, C03 Coast

# ---- A: per-sample tree + ancestry bars + strips ----
tr <- read.tree(file.path(F, "iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.rooted_porch.remove5_contamination.contree"))
BASAL5 <- c("182-1_221_356_S104_L001_clean_q20_sorted_dedup_abra2.bam", "182-4_300_277_S180_L001_clean_q20_sorted_dedup_abra2.bam", "165-1_207_370_S149_L003_clean_q20_sorted_dedup_abra2.bam",
            "165-2_259_318_S66_L001_clean_q20_sorted_dedup_abra2.bam", "165-3_085_108_S86_L001_clean_q20_sorted_dedup_abra2.bam")   # basal 5-sample clade sister to all others, removed for display (user)
tr <- drop.tip(tr, c("Porch", BASAL5, "SCH_abra2.bam"))   # SCH excluded from South anc group; dropped to avoid a gap (user); tr <- keep.tip(tr, intersect(tr$tip.label, ind$BAM)); tr <- ladderize(tr, right = FALSE)
tipclade <- setNames(ind$clade, ind$BAM)
gi <- groupOTU(tr, split(names(tipclade), tipclade)[c("North", "South", "Coast")])
pt <- ggtree(gi, aes(colour = group), linewidth = 0.12, branch.length = "none") + scale_colour_manual(values = c(CLADE, "0" = "grey50"), guide = "none")
td <- pt$data[pt$data$isTip, c("label", "y")]; mx <- max(pt$data$x)
qb <- do.call(rbind, lapply(c("C01", "C02", "C03"), function(k) data.frame(label = ind$BAM, comp = k, q = ind[[k]])))
qb <- merge(qb, td, by = "label"); qb$comp <- factor(qb$comp, levels = c("C02", "C03", "C01"))
w <- mx * 1.45; x0 <- mx * 1.02
qb <- qb[order(qb$label, qb$comp), ]; qb$xe <- ave(qb$q, qb$label, FUN = cumsum); qb$xs <- qb$xe - qb$q
gs <- merge(data.frame(label = ind$BAM, g = ind$g, clade = ind$clade), td, by = "label")
pA <- pt + geom_rect(data = qb, aes(xmin = x0 + xs * w, xmax = x0 + xe * w, ymin = y - 0.5, ymax = y + 0.5, fill = comp), inherit.aes = FALSE) +
  geom_rect(data = gs[!is.na(gs$g), ], aes(xmin = x0 + w * 1.05, xmax = x0 + w * 1.2, ymin = y - 0.5, ymax = y + 0.5, fill = g), inherit.aes = FALSE) +
  geom_rect(data = gs, aes(xmin = x0 + w * 1.25, xmax = x0 + w * 1.36, ymin = y - 0.5, ymax = y + 0.5, fill = paste0("c_", clade)), inherit.aes = FALSE) +
  scale_fill_manual(values = c(setNames(KC, c("C01", "C02", "C03")), GROUP, c_North = CLADE[["North"]], c_South = CLADE[["South"]], c_Coast = CLADE[["Coast"]]),
                    breaks = GROUP_ORDER, name = "Focal groups") +
  annotate("text", x = c(x0 + w / 2, x0 + w * 1.125, x0 + w * 1.305), y = max(td$y) + c(8, 4, 4), label = c("K = 3", "Focal groups", "Clade"), size = TXT, angle = c(0, 90, 90), hjust = c(0.5, 1, 1)) +
  scale_y_reverse() + coord_cartesian(clip = "off") + theme(legend.position = "none", plot.margin = margin(2, 2, 30, 2))

# ---- B: TESS3 surface map ----
proj <- "+proj=aea +lat_1=20 +lat_2=60 +lat_0=40 +lon_0=-130 +datum=WGS84 +units=m +no_defs"
gr <- read.delim(file.path(TS, "results/TESS3_K3_descriptive_surface_grid.tsv"))
mixc <- function(a, b, c) { m <- col2rgb(KC) / 255; v <- cbind(a, b, c) %*% t(m); rgb(pmin(v[, 1], 1), pmin(v[, 2], 1), pmin(v[, 3], 1)) }
# dominant ancestry hue, lightened toward white as its proportion falls (1/3 -> white, 1 -> full colour)
dm <- max.col(gr[, c("C01", "C02", "C03")]); mq <- pmax(gr$C01, gr$C02, gr$C03); fr <- pmin(pmax((mq - 1/3) / (2/3), 0), 1)
base <- col2rgb(KC[dm]) / 255; gr$col <- rgb(1 - fr * (1 - base[1, ]), 1 - fr * (1 - base[2, ]), 1 - fr * (1 - base[3, ]))
world <- ne_countries(scale = 50, returnclass = "sf"); world <- world[world$continent == "North America", ]; world <- st_make_valid(st_transform(world, proj))
pts <- st_transform(st_as_sf(ind, coords = c("Long", "Lat"), crs = 4326, remove = FALSE), proj); xy <- st_coordinates(pts); ind$x <- xy[, 1]; ind$y <- xy[, 2]
xl <- range(c(gr$x, ind$x)) + c(-1e5, 1e5); yl <- range(c(gr$y, ind$y)) + c(-1e5, 1e5)
loc <- unique(ind[, c("x", "y", "g")]); loc6 <- loc[!is.na(loc$g), ]
pB <- ggplot() + geom_sf(data = world, fill = "grey95", colour = "grey60", linewidth = 0.15) +
  geom_tile(data = gr, aes(x, y, fill = I(col)), width = 50000, height = 50000, alpha = 0.9) +
  geom_sf(data = world, fill = NA, colour = "grey45", linewidth = 0.15) +
  geom_point(data = unique(ind[, c("x", "y")]), aes(x, y), size = 0.35, colour = "grey15") +
  geom_point(data = loc6, aes(x, y, colour = g), shape = 21, size = 1.8, stroke = 0.7, fill = NA) +
  scale_colour_manual(values = GROUP, guide = "none") + coord_sf(crs = st_crs(proj), xlim = xl, ylim = yl, expand = FALSE) +
  labs(x = NULL, y = NULL) + theme_ch4(B) + small + theme(panel.background = element_rect(fill = "white"), axis.text = element_text(size = B))
kl <- data.frame(k = factor(c("North", "Coast", "South"), levels = c("North", "Coast", "South")), x = 1, y = 3:1)
pBk <- ggplot(kl, aes(x, y, fill = k)) + geom_tile(width = 0.6, height = 0.8) + geom_text(aes(x = 1.5, label = paste(k, "ancestry")), hjust = 0, size = TXT) +
  annotate("text", x = 0.7, y = 0.25, label = "dominant component; lighter = more mixed", hjust = 0, size = TXT, colour = "grey30") +
  scale_fill_manual(values = CLADE, guide = "none") + xlim(0.6, 4) + theme_void()
pB <- pB + inset_element(pBk, left = 0.02, bottom = 0.02, right = 0.5, top = 0.22)

# ---- C: PCA ----
pc <- read.delim(file.path(O, "pca/pca_662_with_groups.tsv")); ev <- scan(file.path(O, "pca/guttatus_662_4fold_ldpruned.eigenval"), quiet = TRUE)
tr_g <- as.numeric(readLines(file.path(O, "pca/grm_trace.txt"))[1]); ve <- 100 * ev / tr_g
pc$g <- gl[pm$group[match(pc$IID, pm$BAM)]]
LC <- setNames(sapply(CLADE, function(cc) grDevices::adjustcolor(cc, alpha.f = 0.35)), names(CLADE))
pC <- ggplot(pc, aes(PC1, PC2)) + geom_point(data = pc[is.na(pc$g), ], aes(colour = clade), size = 0.7) + scale_colour_manual(values = LC, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 1.5, alpha = 1))) +
  ggnewscale::new_scale_colour() + geom_point(data = pc[!is.na(pc$g), ], aes(fill = g, shape = sub(".* ", "", g)), size = 1.4, stroke = 0.3, colour = "black", alpha = 0.95) +
  scale_fill_manual(values = GROUP, guide = "none") + scale_shape_manual(values = c(core = 21, frontier = 24), labels = c(core = "focal core", frontier = "focal frontier"), name = NULL) +
  guides(shape = guide_legend(override.aes = list(colour = "grey20", fill = "grey60", alpha = 1))) +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2])) + theme_ch4(B) + small +
  theme(legend.position = "inside", legend.position.inside = c(0.01, 0.99), legend.justification = c(0, 1), legend.box = "horizontal",
        legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(0.25, "cm"))

# ---- D: FEEMS ----
# inset for C: sampling sites coloured by clade (placed in the empty lower-left of the PCA)
sites <- unique(ind[, c("x", "y", "clade")])
pCm <- ggplot() + geom_sf(data = world, fill = "grey95", colour = "grey65", linewidth = 0.1) +
  geom_point(data = sites, aes(x, y, colour = clade), size = 0.45) + scale_colour_manual(values = CLADE, guide = "none") +
  coord_sf(crs = st_crs(proj), xlim = xl, ylim = yl, expand = FALSE) + theme_void() +
  theme(panel.border = element_rect(colour = "grey50", fill = NA, linewidth = 0.3), panel.background = element_rect(fill = "white", colour = NA))
np <- read.csv(file.path(FE, "nodepos_selected.csv"), header = FALSE); ew <- read.csv(file.path(FE, "edgew_selected.csv"), header = FALSE, col.names = c("i", "j", "w"))
ew$x <- np$V1[ew$i + 1]; ew$y <- np$V2[ew$i + 1]; ew$xe <- np$V1[ew$j + 1]; ew$ye <- np$V2[ew$j + 1]; ew$lw <- log10(ew$w / mean(ew$w))
toP <- function(lon, lat) st_coordinates(st_transform(st_as_sf(data.frame(lon, lat), coords = c("lon", "lat"), crs = 4326), proj))
a <- toP(ew$x, ew$y); b <- toP(ew$xe, ew$ye); ew$X <- a[, 1]; ew$Y <- a[, 2]; ew$XE <- b[, 1]; ew$YE <- b[, 2]
pD <- ggplot() + geom_sf(data = world, fill = "grey95", colour = "grey60", linewidth = 0.15) +
  geom_segment(data = ew, aes(X, Y, xend = XE, yend = YE, colour = pmax(pmin(lw, 1), -1)), linewidth = 0.25) +
  geom_point(data = unique(ind[, c("x", "y")]), aes(x, y), size = 0.3, colour = "grey15") +
  scale_colour_gradientn(colours = c("#994000", "#FF8C1A", "#FFFFFF", "#33D6FF", "#006680"), limits = c(-1, 1), breaks = c(-1, 0, 1), labels = c("0.1", "1", "10"),   # 10 Dec: CV fit spans 10^-0.94..10^0.3 (1-99%)

                         name = "Migration\n(w / mean w)") + coord_sf(crs = st_crs(proj), xlim = xl, ylim = yl, expand = FALSE) + labs(x = NULL, y = NULL) +
  theme_ch4(B) + small + theme(panel.background = element_rect(fill = "white"), axis.text = element_text(size = B), legend.position = "inside",
                               legend.position.inside = c(0.02, 0.02), legend.justification = c(0, 0), legend.key.height = unit(3, "mm"), legend.key.width = unit(2.5, "mm"),
                               legend.background = element_blank())

# FEEMS map with focal groups (replaces the TESS3 surface; user)
loc6$lin <- sub(".* ", "", loc6$g)
pD <- pD + geom_point(data = loc6, aes(x, y, fill = g, shape = lin), size = 1.9, stroke = 0.35, colour = "grey10") +
  scale_fill_manual(values = GROUP, name = NULL) + scale_shape_manual(values = c(core = 21, frontier = 24), guide = "none") +
  guides(colour = guide_colourbar(order = 1), fill = guide_legend(override.aes = list(shape = rep(c(21, 24), 3), size = 2), ncol = 1, order = 2)) +
  theme(legend.box = "horizontal", legend.box.just = "bottom", legend.spacing.x = unit(1.5, "mm"))   # group key to the right of the migration key (user, 14 Dec)
pD$layers[[3]]$aes_params$colour <- "grey65"; pD$layers[[3]]$aes_params$size <- 0.25
# ---- E: herodotools maps (0.5-degree cells, lineage ranges from per-lineage MaxEnt current ENMs, min 7 records; 23-lineage tree):
#      lineage richness and mean relative lineage arrival depth (Grafen-depth tree). Focal groups as shapes. LGM refugia not shown (user). ----
HM <- read.delim(file.path(F, "herodotools/lineage_enm_current_maxent_min7_no_thin_grid0d5deg/lineage_enm_current_maxent_min7_no_thin_grid0d5_cell_metrics.tsv"))
hxy <- st_coordinates(st_transform(st_as_sf(HM, coords = c("Long", "Lat"), crs = 4326), proj)); HM$x <- hxy[, 1]; HM$y <- hxy[, 2]
hmap <- function(v, lab, pal) ggplot() + geom_sf(data = world, fill = "grey95", colour = "grey70", linewidth = 0.1) +
  geom_tile(data = HM, aes(x, y, fill = .data[[v]]), width = 52000, height = 52000) +
  geom_sf(data = world, fill = NA, colour = "grey55", linewidth = 0.1) +
  scale_fill_viridis_c(option = "viridis", name = lab) +
  coord_sf(crs = st_crs(proj), xlim = xl, ylim = yl, expand = FALSE) + labs(x = NULL, y = NULL) + theme_ch4(B) + small +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(), panel.border = element_rect(colour = "grey60", fill = NA, linewidth = 0.3),
        panel.background = element_rect(fill = "white"), legend.position = "inside", legend.position.inside = c(0.02, 0.02), legend.justification = c(0, 0),
        legend.key.height = unit(2.6, "mm"), legend.key.width = unit(2.2, "mm"), legend.background = element_blank(), legend.title = element_text(size = B))
pE <- (hmap("n_lineages", "Lineage\nrichness", "viridis") | hmap("mean_relative_grafen_depth", "Lineage\narrival\ndepth", "cividis")) + plot_layout(widths = c(1, 1))

# ---- F: inbreeding-robust population diversity vs distance from the clade core. He from ONE random allele per plant (pseudohaploid;
#      software/pop_he_pseudohaploid_pop55.py), the 55 GEA populations (>= 4 plants), all cross types; core = centroid of the clade's ancestral focal group. ----
hp <- read.delim(file.path(O, "results/population_He_pseudohaploid_pop55.tsv"))
hp$clade <- factor(c(northern = "North", southern = "South", coastal = "Coast")[hp$clade], levels = c("North", "Coast", "South"))
core <- aggregate(cbind(Long, Lat) ~ clade, data = transform(ind[!is.na(ind$g) & grepl("core", ind$g), ], clade = sub(" .*", "", g)), FUN = mean)
hav <- function(lo1, la1, lo2, la2) { r <- pi / 180; 6371 * 2 * asin(sqrt(sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2)) }
hp$km <- hav(hp$Long, hp$Lat, core$Long[match(hp$clade, core$clade)], core$Lat[match(hp$clade, core$clade)])
rs <- do.call(rbind, lapply(levels(hp$clade), function(c) { x <- hp[hp$clade == c, ]; ct <- suppressWarnings(cor.test(x$km, x$He, method = "spearman"))
  data.frame(clade = factor(c, levels = levels(hp$clade)), rho = unname(ct$estimate), p = ct$p.value, n = nrow(x),
             lab = sprintf("rho = %.2f\n%s\nn = %d", ct$estimate, sub("^p = <", "p < ", paste("p =", format.pval(ct$p.value, digits = 2, eps = 1e-4))), nrow(x))) }))
write.table(rs[, 1:4], file.path(O, "results/He_pseudohaploid_vs_distance_from_core_pop55.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(hp, file.path(O, "results/He_pseudohaploid_population_distance_pop55.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
pF <- ggplot(hp, aes(km, He, colour = clade)) + geom_point(size = 0.9, alpha = 0.7) + geom_smooth(aes(fill = clade), method = "lm", se = TRUE, level = 0.95, alpha = 0.2, linewidth = 0.5, formula = y ~ x) +
  geom_text(data = rs, aes(x = Inf, y = Inf, label = lab), inherit.aes = FALSE, hjust = 1.05, vjust = 1.2, size = TXT, lineheight = 0.9) +
  facet_wrap(~ clade, nrow = 1, scales = "free_x") + scale_y_continuous(expand = expansion(mult = c(0.05, 0.35))) +
  scale_x_continuous(breaks = function(l) if (max(l) > 2000) seq(0, 3000, 1500) else pretty(l, n = 3)) +
  scale_colour_manual(values = CLADE, guide = "none") + scale_fill_manual(values = CLADE, guide = "none") +
  labs(x = "Distance from the estimated clade origin (km)", y = "He (one allele per plant)") + theme_ch4(B) + small

if (!exists("NO_SAVE")) {
W <- function(p) wrap_elements(full = p)
pC <- pC + inset_element(pCm, left = 0.0, bottom = 0.0, right = 0.3, top = 0.5)
right <- (W(pD) / W(pC)) + plot_layout(heights = c(1.55, 1))
fig <- ((W(pA) | right) + plot_layout(widths = c(1.1, 1.2))) / ((W(pE) | W(pF)) + plot_layout(widths = c(1.15, 1))) + plot_layout(heights = c(3.0, 1.25)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10), plot.tag.position = c(0, 1.01), plot.margin = margin(8, 2, 2, 2))
ggsave(file.path(O, "figures/Fig1_overview.png"), fig, width = 7.5, height = 8.2, dpi = 400, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/Fig1_overview.pdf"), fig, width = 7.5, height = 8.2, device = grDevices::cairo_pdf)
cat("done\n")
}
