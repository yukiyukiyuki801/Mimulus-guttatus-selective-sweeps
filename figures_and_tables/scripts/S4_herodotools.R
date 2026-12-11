# supplementary figure "Lineage ENMs and Herodotools evoregions".
# Re-plots the user's completed Herodotools run read-only (no re-analysis):
#   herodotools/lineage_enm_current_maxent_min7_no_thin_grid0d5deg/  (18 lineages with >= 7 occurrences, 0.5-degree grid, 1,943 cells)
#   ENM: MaxEnt, current WorldClim 5 arc-min, 6 BIO variables (bio5, bio6, bio12, bio15, bio8, bio18; greedy |Spearman rho| < 0.7),
#        no occurrence thinning, max-sens+spec threshold -> binary presence, aggregated to 0.5 degree (enm/sdm_modeling_lineages_no_thin_current_maxent/combined).
#   Herodotools calc_evoregions: PCPS (3 axes) + k-means, K chosen by elbow (max distance to line) over K = 1..12 -> K = 4 (A-D);
#   calc_insitu_diversification (equal splits) and calc_age_arrival (relative Grafen depth; topology-based, not calendar time).
# A  binary predicted presence of each lineage on the 0.5-degree analysis grid (training AUC / TSS in titles)
# B  K diagnostic (within-cluster sum of squares vs K; elbow distance), C  K = 2, 3, 5, 6 solutions
# D  K = 4 evoregions used everywhere downstream (BioGeoBEARS regions A-D), E  in-situ diversification (proportion),
# F  calc_dispersal_from: share of each cell's lineages dispersed from source region B, C or D (no node hard-called to A).
# Lineage richness and relative arrival depth are in main Fig 1E, so they are NOT repeated here (user, 7 Dec 2026).
# Run: module load R/4.4.1-foss-2022b; Rscript software/S4_herodotools.R
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg); library(sf); library(rnaturalearth)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R")); source(file.path(O, "software/biogeo_helpers.R"))
B <- 8
H <- file.path(F, "herodotools/lineage_enm_current_maxent_min7_no_thin_grid0d5deg"); P <- file.path(H, "lineage_enm_current_maxent_min7_no_thin_grid0d5")
E <- file.path(F, "enm/sdm_modeling_lineages_no_thin_current_maxent/combined")
pa <- read.delim(paste0(P, "_cell_by_lineage_presence_absence.tsv"), check.names = FALSE); names(pa)[1] <- "grid_cell"
cm <- read.delim(paste0(P, "_cell_metrics.tsv"))
kd <- read.delim(paste0(P, "_evoregion_k_diagnostic.tsv"))
ka <- read.delim(paste0(P, "_evoregion_assignments_K2_to_K12.tsv"))
stopifnot(nrow(cm) == 1943, all(pa$grid_cell %in% cm$grid_cell), kd$k[kd$selected_in_saved_run] == 4)
# K = 4 in the K2-K12 table must reproduce the saved run
k4 <- merge(ka[ka$k == 4, c("grid_cell", "evoregion")], cm[, c("grid_cell", "evoregion")], by = "grid_cell")
# the K2-K12 re-run reproduces the saved K = 4 partition exactly; only the letters are permuted
tt <- table(k4$evoregion.x, k4$evoregion.y); stopifnot(all(rowSums(tt > 0) == 1), all(colSums(tt > 0) == 1))
rc <- read.delim(file.path(BGB, "inputs/region_cells.tsv"))
stopifnot(nrow(rc) == 1943)

proj <- "+proj=aea +lat_1=20 +lat_2=60 +lat_0=40 +lon_0=-130 +datum=WGS84 +units=m +no_defs"
sq <- function(x, y) st_polygon(list(matrix(c(x - .25, y - .25, x + .25, y - .25, x + .25, y + .25, x - .25, y + .25, x - .25, y - .25), ncol = 2, byrow = TRUE)))
cells <- st_transform(st_sf(cm, geometry = st_sfc(mapply(sq, cm$Long, cm$Lat, SIMPLIFY = FALSE), crs = 4326)), proj)
world <- ne_countries(scale = 50, returnclass = "sf"); world <- world[world$continent == "North America", ]; world <- st_make_valid(st_transform(world, proj))
bb <- st_bbox(cells); XL <- bb[c(1, 3)] + c(-1.5e5, 1.5e5); YL <- bb[c(2, 4)] + c(-1e5, 1e5)
basemap <- function(base = B) list(geom_sf(data = world, fill = "grey95", colour = "grey75", linewidth = 0.08),
  coord_sf(crs = st_crs(proj), xlim = XL, ylim = YL, expand = FALSE),
  theme_void(base_size = base, base_family = "Helvetica"),
  theme(panel.border = element_rect(colour = "grey60", fill = NA, linewidth = 0.25), plot.title = element_text(size = base, hjust = 0.5, margin = margin(0, 0, 1, 0))))

# ---- A: lineage presence on the analysis grid ----
lin <- names(pa)[-1]
ev <- do.call(rbind, lapply(lin, function(l) { e <- read.delim(file.path(E, paste0(l, "_model_evaluation.tsv"))); data.frame(lineage = l, AUC = e$AUC[1], TSS = e$TSS[1]) }))
ev$n <- sapply(ev$lineage, function(l) sum(pa[[l]] > 0))
ev$clade <- c(N = "North", S = "South", C = "Coast")[substr(ev$lineage, 1, 1)]
ev$num <- as.integer(sub(".*node", "", ev$lineage))
ev <- ev[order(match(ev$clade, c("North", "South", "Coast")), ev$num), ]
long <- do.call(rbind, lapply(lin, function(l) { g <- cells[cells$grid_cell %in% pa$grid_cell[pa[[l]] > 0], "geometry"]; g$lineage <- l; g }))
long$lineage <- factor(long$lineage, levels = ev$lineage)
long$clade <- c(N = "North", S = "South", C = "Coast")[substr(as.character(long$lineage), 1, 1)]
labs_A <- setNames(sprintf("%s\nAUC %.2f, TSS %.2f", ev$lineage, ev$AUC, ev$TSS), ev$lineage)
pA <- ggplot() + basemap() + geom_sf(data = long, aes(fill = clade), colour = NA) + scale_fill_manual(values = CLADE, guide = "none") +
  geom_sf(data = world, fill = NA, colour = "grey55", linewidth = 0.06) + coord_sf(crs = st_crs(proj), xlim = XL, ylim = YL, expand = FALSE) +
  facet_wrap(~lineage, ncol = 6, labeller = as_labeller(labs_A)) +
  theme(strip.text = element_text(size = B, lineheight = 0.9, margin = margin(1, 0, 1, 0)), panel.spacing = unit(2, "pt"))

# ---- B: K diagnostic ----
kd$sel <- kd$k == 4
pB <- ggplot(kd, aes(k, total_withinss)) + geom_line(linewidth = 0.4) + geom_point(aes(fill = sel), shape = 21, size = 1.6, stroke = 0.3) +
  scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") +
  annotate("text", x = 4.6, y = kd$total_withinss[kd$k == 4] + 25, label = "K = 4 (elbow)", hjust = 0, size = B / 2.845, family = "Helvetica") +
  scale_x_continuous(breaks = c(1, 4, 8, 12)) + labs(x = "Number of evoregions (K)", y = "Within-cluster SS") + theme_ch4(B) + theme(plot.margin = margin(14, 4, 2, 4))

# ---- C: alternative K ----
kk <- c(2, 3, 5, 6)
# colour each cluster by the saved K = 4 region it overlaps most (largest cluster keeps that colour; extra clusters get extra colours)
EXTRA <- c("#56B4E9", "#009E73", "#F0E442", "#0072B2")
kl <- do.call(rbind, lapply(kk, function(k) { a <- ka[ka$k == k, c("grid_cell", "evoregion")]
  a$saved <- cm$evoregion[match(a$grid_cell, cm$grid_cell)]; tb <- table(a$evoregion, a$saved)
  best <- colnames(tb)[apply(tb, 1, which.max)]; sz <- rowSums(tb); col <- REGION[best]; names(col) <- rownames(tb)
  dup <- duplicated(best[order(-sz)]); extra <- rownames(tb)[order(-sz)][dup]; col[extra] <- EXTRA[seq_along(extra)]
  g <- merge(cells[, "grid_cell"], a, by = "grid_cell"); g$K <- paste0("K = ", k); g$col <- col[g$evoregion]; g }))
pC <- ggplot() + basemap() + geom_sf(data = kl, aes(fill = col), colour = NA) + scale_fill_identity() +
  coord_sf(crs = st_crs(proj), xlim = XL, ylim = YL, expand = FALSE) + facet_wrap(~K, nrow = 1) + theme(strip.text = element_text(size = B, margin = margin(1, 0, 1, 0)), panel.spacing = unit(2, "pt"))

# ---- D-G: K = 4 evoregions and cell metrics ----
cells$evoregion <- rc$evoregion[match(paste(cells$Long, cells$Lat), paste(rc$Long, rc$Lat))]
stopifnot(!any(is.na(cells$evoregion)), mean(cells$evoregion == cm$evoregion[match(cells$grid_cell, cm$grid_cell)]) == 1)
pD <- ggplot() + basemap() + geom_sf(data = cells, aes(fill = evoregion), colour = NA) + scale_fill_manual(values = REGION, labels = REGION_LAB, name = NULL) +
  coord_sf(crs = st_crs(proj), xlim = XL, ylim = YL, expand = FALSE) + labs(title = "K = 4 evoregions") +
  theme(legend.position = "bottom", legend.key.size = unit(0.22, "cm"), legend.text = element_text(size = B), legend.margin = margin(0, 0, 0, 0)) + guides(fill = guide_legend(nrow = 2))
cmap <- function(var, title, lab, opt = "mako", dir = -1) ggplot() + basemap() + geom_sf(data = cells, aes(fill = .data[[var]]), colour = NA) +
  scale_fill_viridis_c(option = opt, direction = dir, name = lab, breaks = c(0, 0.5, 1)) + coord_sf(crs = st_crs(proj), xlim = XL, ylim = YL, expand = FALSE) + labs(title = title) +
  theme(legend.position = "bottom", legend.key.height = unit(0.15, "cm"), legend.key.width = unit(0.45, "cm"), legend.text = element_text(size = B),
        legend.title = element_text(size = B, vjust = 0.9), legend.margin = margin(0, 0, 0, 0))
pE <- cmap("prop_comm_mean_equal_splits", "In-situ diversification", "Proportion", "rocket")
dfm <- read.delim(paste0(P, "_dispersal_from_by_source_evoregion_complete_A_to_D.tsv"), check.names = FALSE); names(dfm)[1] <- "grid_cell"
dl <- do.call(rbind, lapply(c("B", "C", "D"), function(r) { g <- merge(cells[, "grid_cell"], data.frame(grid_cell = dfm$grid_cell, v = dfm[[r]]), by = "grid_cell")
  g$src <- paste("From", REGION_LAB[r]); g[!is.na(g$v), ] }))
pF <- ggplot() + basemap() + geom_sf(data = dl, aes(fill = v), colour = NA) + scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, 1), name = "Share of lineages") +
  coord_sf(crs = st_crs(proj), xlim = XL, ylim = YL, expand = FALSE) + facet_wrap(~src, nrow = 1) + labs(title = "Dispersal source") +
  theme(strip.text = element_text(size = B, margin = margin(1, 0, 1, 0)), panel.spacing = unit(2, "pt"), legend.position = "bottom",
        legend.key.height = unit(0.15, "cm"), legend.key.width = unit(0.6, "cm"), legend.text = element_text(size = B), legend.title = element_text(size = B, vjust = 0.9), legend.margin = margin(0, 0, 0, 0))

W <- function(p) wrap_elements(full = p)
row2 <- (W(pB) | W(pC)) + plot_layout(widths = c(1, 3.2))
row3 <- (W(pD) | W(pE) | W(pF)) + plot_layout(widths = c(1, 1, 2.3))
fig <- (W(pA) / row2 / row3) + plot_layout(heights = c(3.2, 1.25, 1.75)) +
  plot_annotation(tag_levels = list(c("A", "B", "C", "D", "E", "F"))) & theme(plot.tag = element_text(size = 10, face = "bold", family = "Helvetica"))
write.table(ev, file.path(O, "results/S_herodotools_lineage_enm_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ggsave(file.path(O, "figures/S4_Fig_herodotools.png"), fig, width = 7.5, height = 8.75, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/S4_Fig_herodotools.pdf"), fig, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
cat("done\n")
