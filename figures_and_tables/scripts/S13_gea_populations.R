# S13 Fig, the 55 populations used for the GEA (BayPass / WZA).
# Rule (scripts/190_make_cladeaware_max20_diversity_inputs.py): the 662 accepted guttatus plants; sampling sites of the same IQ-TREE
#   clade within 50 km are merged (single linkage), units with > 20 plants are split, units with < 4 plants are dropped -> 55 populations,
#   559 plants (103 plants dropped). Files: population_diversity_662_corrected_4fold/merged50km_cladeaware_max20_min4.{population,sample}_metadata.tsv,
#   .dropped_samples.tsv. Small dots = sampling sites, lines = site to population centre, circles = population centre sized by plants,
#   x = sites whose plants were dropped. A North, B North enlarged, C South, D Coast, each at its own extent.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg); library(sf); library(rnaturalearth)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
source(file.path(O, "style/ch4_palette.R")); B <- 8
PD <- file.path(F, "population_diversity_662_corrected_4fold"); pfx <- "merged50km_cladeaware_max20_min4"
pm <- read.delim(file.path(PD, paste0(pfx, ".population_metadata.tsv"))); sm <- read.delim(file.path(PD, paste0(pfx, ".sample_metadata.tsv")))
dr <- read.delim(file.path(PD, paste0(pfx, ".dropped_samples.tsv"))); stopifnot(nrow(pm) == 55, nrow(sm) == 559, nrow(dr) == 103)
an <- read.csv(file.path(F, "iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv"))
dr <- merge(dr, an[, c("BAM", "Lat", "Long")], by.x = "sample", by.y = "BAM"); stopifnot(nrow(dr) == 103)
CL <- c(northern = "North", southern = "South", coastal = "Coast")
proj <- "+proj=aea +lat_1=20 +lat_2=60 +lat_0=40 +lon_0=-130 +datum=WGS84 +units=m +no_defs"
toP <- function(lon, lat) st_coordinates(st_transform(st_as_sf(data.frame(lon, lat), coords = c("lon", "lat"), crs = 4326), proj))
site <- unique(sm[, c("population", "PopCode", "latitude", "longitude", "iqtree_three_clade")]); site <- merge(site, pm[, c("population", "latitude", "longitude")], by = "population", suffixes = c("", "_c"))
site[, c("x", "y")] <- toP(site$longitude, site$latitude); site[, c("xc", "yc")] <- toP(site$longitude_c, site$latitude_c); site$clade <- CL[site$iqtree_three_clade]
pm[, c("x", "y")] <- toP(pm$longitude, pm$latitude); pm$clade <- CL[pm$majority_clade]
ds <- unique(dr[, c("Lat", "Long")]); ds[, c("x", "y")] <- toP(ds$Long, ds$Lat)
world <- ne_countries(scale = 10, returnclass = "sf"); world <- st_make_valid(st_transform(world[world$continent == "North America", ], proj))
lk <- c(northern = "North", southern = "South", coastal = "Coast"); ds$clade <- CL[dr$iqtree_three_clade[match(paste(ds$Lat, ds$Long), paste(dr$Lat, dr$Long))]]
mapc <- function(cl, box = NULL, ttl = NULL) { st <- site[site$clade == cl, ]; pp <- pm[pm$clade == cl, ]; dd <- ds[ds$clade %in% cl, ]
  if (is.null(box)) { xl <- range(c(st$x, dd$x)); yl <- range(c(st$y, dd$y)) } else { b <- toP(box[1:2], box[3:4]); xl <- range(b[, 1]); yl <- range(b[, 2]) }
  pad <- 0.05 * max(diff(xl), diff(yl)) + 2e4; xl <- xl + c(-pad, pad); yl <- yl + c(-pad, pad)
  ggplot() + geom_sf(data = world, fill = "grey95", colour = "grey60", linewidth = 0.15) +
    geom_point(data = dd, aes(x, y), shape = 4, size = 0.9, colour = "grey50", stroke = 0.4) +
    geom_segment(data = st, aes(x, y, xend = xc, yend = yc), colour = CLADE[[cl]], linewidth = 0.35) +
    geom_point(data = st, aes(x, y), colour = CLADE[[cl]], size = 0.6) +
    geom_point(data = pp, aes(x, y, size = n_samples), shape = 21, fill = CLADE[[cl]], colour = "black", stroke = 0.3, alpha = 0.6) +
    scale_size_area(max_size = 5, limits = c(1, 20), breaks = c(4, 10, 20), name = "Plants per\npopulation") +
    coord_sf(crs = st_crs(proj), xlim = xl, ylim = yl, expand = FALSE) +
    labs(x = NULL, y = NULL, title = if (is.null(ttl)) sprintf("%s: %d populations, %d plants", cl, nrow(pp), sum(pp$n_samples)) else ttl) + theme_ch4(B) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(), plot.title = element_text(size = B, face = "bold"),
          legend.text = element_text(size = B), legend.title = element_text(size = B), panel.border = element_rect(fill = NA, colour = "grey60", linewidth = 0.3)) }
L <- theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98), legend.justification = c(1, 1), legend.background = element_rect(fill = alpha("white", 0.8), colour = NA))
# zoom box for the crowded North range (lon -124.6 to -119.5, lat 37.5 to 46.5); dashed rectangle in A
zb <- c(-124.6, -119.5, 37.5, 46.5); zr <- toP(c(zb[1], zb[2], zb[2], zb[1], zb[1]), c(zb[3], zb[3], zb[4], zb[4], zb[3]))
pA <- mapc("North") + L + annotate("path", x = zr[, 1], y = zr[, 2], linetype = "dashed", linewidth = 0.3)
pZ <- mapc("North", box = zb, ttl = "North, enlarged (dashed box in A)") + theme(legend.position = "none")
p <- (pA | pZ) / ((mapc("South") + L) | (mapc("Coast") + theme(legend.position = "none"))) + plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 11))
ggsave(file.path(O, "figures/S13_Fig_gea_populations.png"), p, width = 7.5, height = 8.5, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/S13_Fig_gea_populations.pdf"), p, width = 7.5, height = 8.5, device = grDevices::cairo_pdf)
write.table(data.frame(population = pm$population, clade = pm$clade, n_plants = pm$n_samples, n_sites = pm$n_popcodes, sites = pm$popcodes,
  latitude = round(pm$latitude, 4), longitude = round(pm$longitude, 4)), file.path(O, "results/S12_gea_populations.tsv"), sep = "	", quote = FALSE, row.names = FALSE)
cat("done
")
