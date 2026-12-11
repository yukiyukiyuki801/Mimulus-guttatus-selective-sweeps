# shared helpers for the BioGeoBEARS panels (S2 Fig A, Fig 1F component).
# Reads the completed 22-clade dated BioGeoBEARS run read-only. 7 Dec 2026 (user): show max 1 area only (single-region ranges);
# max1 DIVALIKE+J, DEC+J and BAYAREALIKE+J tie (lnL -21.393); DIVALIKE+J is the nominal selected model. Set BGB_MAX/BGB_MODEL to override.
# Regions (checked against herodotools/biogeobears_23tips_AD_single_region_20261027/inputs/region_cells.tsv, identical file;
# cell centroids A -115.1/41.4, B -134.8/54.3, C -107.0/32.8, D -122.2/39.7):
#   A interior / Great Basin, B north (Pacific Northwest to Alaska), C southwest (Arizona / New Mexico / Mexico), D California core.
suppressPackageStartupMessages({library(ggplot2); library(ape); library(ggtree); library(sf); library(rnaturalearth)})
if (!exists("BGB_MAX")) BGB_MAX <- "max1"; if (!exists("BGB_MODEL")) BGB_MODEL <- if (BGB_MAX == "max1") "DIVALIKEJ" else "DECJ"
BGB <- file.path(F, "herodotools/biogeobears_22tips_dated_AD_20261108", BGB_MAX)
# Region colours: earth / non-clade hues (clade blue / red / green are reserved). Two-area states are the RGB mean of their regions.
REGION <- c(A = "#E69F00", B = "#8C6BB1", C = "#CC79A7", D = "#4D4D4D")
REGION_LAB <- c(A = "A interior", B = "B north", C = "C southwest", D = "D California")
mixcol <- function(a, b) { m <- (col2rgb(REGION[a]) + col2rgb(REGION[b])) / 2 / 255; rgb(m[1], m[2], m[3]) }
# two-area states: light tints (A+D = light orange, C+D = light pink, B+D = light purple) so they read as "both"
STATE_COL <- c(REGION, "A+D" = "#F7D48A", "C+D" = "#EBC3DA", "B+D" = "#D2C6E6", "A+B" = mixcol("A", "B"), "A+C" = mixcol("A", "C"), "B+C" = mixcol("B", "C"))
CLADE_OF <- function(lab) c(N = "North", S = "South", C = "Coast")[substr(lab, 1, 1)]
read_bgb <- function() {
  tr <- read.tree(file.path(BGB, "inputs/tree.nwk"))
  pr <- read.delim(file.path(BGB, paste0(BGB_MODEL, "_node_range_probabilities.tsv")))
  pr <- pr[pr$state != "null", ]
  ages <- read.delim(file.path(BGB, "node_ages_and_modal_ranges.tsv")); ages <- ages[ages$model == BGB_MODEL, ]
  tips <- read.delim(file.path(BGB, "inputs/tip_ranges.tsv")); names(tips)[1] <- "label"
  tips$region <- names(tips)[2:5][max.col(tips[, 2:5])]
  list(tr = tr, pr = pr, ages = ages, tips = tips)
}
# pie polygons in data units; rx, ry = radius in x / y data units (set so pies look round at the final panel size)
pie_df <- function(x, y, probs, rx, ry, id, n = 60) {
  probs <- probs[probs > 0.005]; probs <- probs / sum(probs); cs <- c(0, cumsum(probs))
  do.call(rbind, lapply(seq_along(probs), function(i) {
    th <- seq(cs[i], cs[i + 1], length.out = max(3, ceiling(n * probs[i]))) * 2 * pi + pi / 2
    data.frame(px = c(x, x + rx * cos(th)), py = c(y, y + ry * sin(th)), state = names(probs)[i], pid = paste(id, i))
  }))
}
region_map <- function(base = 7, proj = "+proj=aea +lat_1=20 +lat_2=60 +lat_0=40 +lon_0=-130 +datum=WGS84 +units=m +no_defs") {
  rc <- read.delim(file.path(BGB, "inputs/region_cells.tsv"))
  polys <- lapply(seq_len(nrow(rc)), function(i) { x <- rc$Long[i]; y <- rc$Lat[i]
    st_polygon(list(matrix(c(x - .25, y - .25, x + .25, y - .25, x + .25, y + .25, x - .25, y + .25, x - .25, y - .25), ncol = 2, byrow = TRUE))) })
  g <- st_transform(st_sf(region = rc$evoregion, geometry = st_sfc(polys, crs = 4326)), proj)
  world <- ne_countries(scale = 50, returnclass = "sf"); world <- world[world$continent == "North America", ]; world <- st_make_valid(st_transform(world, proj))
  bb <- st_bbox(g)
  ggplot() + geom_sf(data = world, fill = "grey95", colour = "grey70", linewidth = 0.1) +
    geom_sf(data = g, aes(fill = region), colour = NA) + geom_sf(data = world, fill = NA, colour = "grey50", linewidth = 0.1) +
    scale_fill_manual(values = REGION, labels = REGION_LAB, name = NULL) +
    coord_sf(crs = st_crs(proj), xlim = bb[c(1, 3)] + c(-2e5, 2e5), ylim = bb[c(2, 4)] + c(-1e5, 1e5), expand = FALSE) +
    theme_void(base_size = base, base_family = "Helvetica") + theme(panel.border = element_rect(colour = "grey60", fill = NA, linewidth = 0.3))
}
# Dated tree with range-probability pies (model BGB_MODEL). nodes = internal node labels to show pies at (NULL = all internal nodes);
# W, H = approximate panel size in inches (for round pies); r = pie radius in inches.
bgb_tree <- function(b, nodes = NULL, W = 3.6, H = 3.6, r = 0.075, base = 7, tiplab = TRUE, xlab_extra = 0.42, hpd = TRUE, xmin = NULL) {
  p <- ggtree(b$tr, linewidth = 0.3, colour = "grey30")
  d <- p$data; rootx <- max(d$x[d$isTip]); d$age <- rootx - d$x
  int <- d[!d$isTip, ]; if (!is.null(nodes)) int <- int[int$label %in% nodes, ]
  if (is.null(xmin)) xmin <- if (hpd) rootx - max(b$ages$upper_975_Ma) - 0.02 else -0.02
  xr <- rootx * (1 + xlab_extra) + 0.05; yr <- diff(range(d$y)) + 1.5
  rx <- r * (xr - xmin) / W; ry <- r * yr / H
  pies <- do.call(rbind, lapply(seq_len(nrow(int)), function(i) {
    q <- b$pr[b$pr$node_label == int$label[i], ]; pv <- setNames(q$probability, q$state)
    pie_df(int$x[i], int$y[i], pv, rx, ry, int$label[i]) }))
  ag <- merge(int[, c("label", "y")], b$ages[, c("node_label", "lower_025_Ma", "upper_975_Ma")], by.x = "label", by.y = "node_label")
  tp <- merge(d[d$isTip, c("label", "x", "y")], b$tips[, c("label", "region")], by = "label"); tp$clade <- CLADE_OF(tp$label)
  tp$short <- sub("_node", " ", tp$label); tp$short <- sub("S_stony", "S stony", tp$short)
  if (hpd) p <- p + geom_segment(data = ag, aes(x = rootx - upper_975_Ma, xend = rootx - lower_025_Ma, y = y, yend = y), colour = "grey75", linewidth = 1.1, alpha = 0.6, inherit.aes = FALSE)
  p <- p + geom_polygon(data = pies, aes(px, py, group = pid, fill = state), colour = "white", linewidth = 0.1, inherit.aes = FALSE) +
    geom_tile(data = tp, aes(x = x + rx * 1.3, y = y, fill = region), width = rx * 1.6, height = 0.75, inherit.aes = FALSE)
  if (tiplab) p <- p + geom_text(data = tp, aes(x = x + rx * 2.6, y = y, label = short, colour = clade), hjust = 0, size = base / 2.845, family = "Helvetica", inherit.aes = FALSE) +
    scale_colour_manual(values = CLADE, guide = "none")
  brk <- seq(0, floor((rootx - xmin) * 5) / 5, by = 0.2)
  p + scale_fill_manual(values = STATE_COL, breaks = names(STATE_COL)[names(STATE_COL) %in% unique(c(pies$state, tp$region))], name = "Range") +
    scale_x_continuous(name = "Million years ago", breaks = rootx - brk, labels = brk, limits = c(xmin, xr), expand = c(0, 0)) +
    theme_tree2() + theme(text = element_text(size = base, family = "Helvetica"), axis.text.x = element_text(size = base),
                                         axis.title.x = element_text(size = base), axis.line.x = element_line(linewidth = 0.3), legend.key.size = unit(0.3, "cm"))
}
