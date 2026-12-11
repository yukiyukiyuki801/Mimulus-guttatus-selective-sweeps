# local FEEMS migration per sampling site and comparisons along latitude and among the six focal groups.
# Input: existing FEEMS fits on 662 M. guttatus (population_structure/feems_662_cv_20261208/results): CV-selected fit (lambda 100,
# lambda_q 1e4; Fig 1B) and the earlier lambda 20 / lambda_q 0.1 fit (sensitivity). No FEEMS refit.
# Local migration of a grid node = mean of log10(w / mean w) over the edges touching it (same scale as Fig 1B). Each plant is assigned to the
# nearest grid node (great-circle); the number of plants per node must equal the FEEMS observed-node counts (column 3 of nodepos).
# Units of analysis are sampled NODES (sites on the same node share one value). Comparisons:
#  - latitude: Spearman rho across sampled nodes within each clade (clade = majority clade of the plants on the node);
#  - six groups: node values per group; derived vs ancestral within clade by Wilcoxon on nodes and a node-label permutation (10,000).
# FEEMS weights are relative and spatially smoothed (strong penalty), so neighbouring nodes are not independent: tests are descriptive.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg); library(sf); library(rnaturalearth)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "population_structure/feems_site_migration_20261210")
FE <- file.path(F, "population_structure/feems_662_cv_20261208/results"); P <- file.path(F, "paper_figures_plosbio_20261204")
source(file.path(P, "style/ch4_palette.R")); source(file.path(P, "software/theme_min8.R")); B <- 8
set.seed(20261210)
ind <- read.delim(file.path(F, "population_structure/tess3_k3_fastmixture_comparison_20261108/results/TESS3_K3_individual_ancestry_aligned.tsv"))
ind$clade <- c(northern = "North", southern = "South", coastal = "Coast")[ind$iqtree_three_clade]
gl <- c(north_anc_node672 = "North anc", north_der_node968 = "North der", south_anc_node1145_noSCH = "South anc",
        south_der_node1194 = "South der", coast_anc_node997 = "Coast anc", coast_der_node1057 = "Coast der")
pm <- read.delim(file.path(F, "selection_scans/six_focal_groups/samples/final_six_focal_groups.popmap.tsv"), header = FALSE, col.names = c("BAM", "group"))
ind$g <- gl[pm$group[match(ind$BAM, pm$BAM)]]
stopifnot(nrow(ind) == 662, sum(!is.na(ind$g)) == 131)
hav <- function(lo1, la1, lo2, la2) { r <- pi / 180; a <- sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2; 2 * 6371 * asin(sqrt(a)) }
# distance of each site to the coastline (km), for the coast-vs-latitude confound
coast <- st_transform(ne_coastline(scale = 50, returnclass = "sf"), 3857)

run <- function(tag) {
  np <- read.csv(file.path(FE, paste0("nodepos_", tag, ".csv")), header = FALSE, col.names = c("lon", "lat", "n"))
  ew <- read.csv(file.path(FE, paste0("edgew_", tag, ".csv")), header = FALSE, col.names = c("i", "j", "w"))
  ew$lw <- log10(ew$w / mean(ew$w))
  inc <- rbind(data.frame(node = ew$i, lw = ew$lw), data.frame(node = ew$j, lw = ew$lw))
  loc <- tapply(inc$lw, inc$node, mean); np$local <- NA; np$local[as.integer(names(loc)) + 1] <- loc
  np$deg <- 0; dg <- table(inc$node); np$deg[as.integer(names(dg)) + 1] <- as.integer(dg)
  ind$node <- sapply(seq_len(nrow(ind)), function(k) which.min(hav(ind$Long[k], ind$Lat[k], np$lon, np$lat))) - 1
  cnt <- table(factor(ind$node, levels = 0:(nrow(np) - 1)))
  parity <- all(as.integer(cnt) == np$n)
  ind$local <- np$local[ind$node + 1]; ind$node_lon <- np$lon[ind$node + 1]; ind$node_lat <- np$lat[ind$node + 1]
  # site table (unique coordinates)
  ind$site <- paste(ind$Long, ind$Lat)
  st <- do.call(rbind, lapply(split(ind, ind$site), function(x) data.frame(PopCode = x$PopCode[1], Long = x$Long[1], Lat = x$Lat[1], n_plants = nrow(x),
        clade = names(sort(table(x$clade), decreasing = TRUE))[1], group = if (all(is.na(x$g))) NA else paste(sort(unique(na.omit(x$g))), collapse = ";"),
        node = x$node[1], node_lon = x$node_lon[1], node_lat = x$node_lat[1], local_migration = x$local[1])))
  pts <- st_transform(st_as_sf(st, coords = c("Long", "Lat"), crs = 4326), 3857)
  st$dist_coast_km <- as.numeric(apply(st_distance(pts, coast), 1, min)) / 1000
  # node table (unit of analysis)
  nd <- do.call(rbind, lapply(split(ind, ind$node), function(x) data.frame(node = x$node[1], lon = x$node_lon[1], lat = x$node_lat[1], n_plants = nrow(x),
        clade = names(sort(table(x$clade), decreasing = TRUE))[1], local_migration = x$local[1])))
  nd$dist_coast_km <- sapply(nd$node, function(k) min(st$dist_coast_km[st$node == k]))
  # group x node table: a node belongs to a group if any of the group's plants sit on it
  gn <- unique(ind[!is.na(ind$g), c("g", "node", "local", "node_lat")]); gn$g <- factor(gn$g, levels = GROUP_ORDER)
  gn$clade <- sub(" .*", "", gn$g)
  lat <- do.call(rbind, lapply(c("North", "South", "Coast", "All"), function(cl) { d <- if (cl == "All") nd else nd[nd$clade == cl, ]
    ct <- suppressWarnings(cor.test(d$lat, d$local_migration, method = "spearman")); cc <- suppressWarnings(cor.test(d$dist_coast_km, d$local_migration, method = "spearman"))
    data.frame(fit = tag, clade = cl, nodes = nrow(d), rho_latitude = unname(ct$estimate), p_latitude = ct$p.value, rho_dist_coast = unname(cc$estimate), p_dist_coast = cc$p.value) }))
  tst <- do.call(rbind, lapply(c("North", "South", "Coast"), function(cl) {
    a <- gn$local[gn$g == paste(cl, "anc")]; d <- gn$local[gn$g == paste(cl, "der")]
    obs <- mean(d) - mean(a); pool <- c(a, d); na <- length(a)
    perm <- replicate(10000, { s <- sample(pool); mean(s[-(1:na)]) - mean(s[1:na]) })
    data.frame(fit = tag, clade = cl, nodes_anc = na, nodes_der = length(d), median_anc = median(a), median_der = median(d),
               diff_mean_der_minus_anc = obs, p_wilcoxon = suppressWarnings(wilcox.test(d, a)$p.value), p_permutation = (sum(abs(perm) >= abs(obs)) + 1) / 10001) }))
  list(np = np, ind = ind, st = st, nd = nd, gn = gn, lat = lat, tst = tst, parity = parity)
}
R <- list(selected = run("selected"), lambda20 = run("lambda20_q0p1"))
for (k in names(R)) { r <- R[[k]]; cat(k, "node-count parity with FEEMS:", r$parity, "\n")
  write.table(r$st, file.path(O, paste0("results/site_local_migration_", k, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(r$nd, file.path(O, paste0("results/node_local_migration_", k, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(r$gn, file.path(O, paste0("results/group_nodes_", k, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE) }
lat <- rbind(R$selected$lat, R$lambda20$lat); tst <- rbind(R$selected$tst, R$lambda20$tst)
write.table(lat, file.path(O, "results/latitude_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(tst, file.path(O, "results/group_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(lat, digits = 3); print(tst, digits = 3)

# ---- figure: A latitude (sampled nodes, coloured by clade; six-group nodes outlined), B six groups (box + points) ----
fig <- function(r, ttl) {
  nd <- r$nd; nd$clade <- factor(nd$clade, levels = c("North", "South", "Coast")); gn <- r$gn
  lt <- r$lat[r$lat$clade != "All", ]; fp <- function(p) ifelse(p < 1e-4, "p < 0.0001", sprintf("p = %.2g", p)); lt$lab <- sprintf("%s: rho = %.2f, %s", lt$clade, lt$rho_latitude, fp(lt$p_latitude))
  pA <- ggplot(nd, aes(lat, local_migration, colour = clade)) + geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_point(size = 1.2, alpha = 0.75) + geom_smooth(method = "loess", se = FALSE, linewidth = 0.5, formula = y ~ x, span = 0.9) +
    scale_colour_manual(values = CLADE, name = NULL) + labs(x = "Latitude (°N)", y = "Local migration\nlog10(w / mean w)", subtitle = paste(lt$lab, collapse = "\n")) + theme_ch4(B) + small8 + theme(legend.position = "none", plot.subtitle = element_text(size = B))
  tt <- r$tst; tt$x <- 1.5; tt$lab <- ifelse(tt$p_permutation < 0.001, "perm. p < 0.001", sprintf("perm. p = %.3f", tt$p_permutation))
  gn$lin <- ifelse(grepl("anc", gn$g), "anc", "der")
  pB <- ggplot(gn, aes(lin, local, colour = g)) + geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_boxplot(fill = NA, width = 0.6, outlier.shape = NA, linewidth = 0.35) +
    geom_point(aes(shape = g), position = position_jitter(width = 0.12, height = 0, seed = 1), size = 1.2, fill = "white") +
    geom_text(data = tt, aes(x = x, y = Inf, label = lab), inherit.aes = FALSE, vjust = 1.3, size = TXT) +
    facet_wrap(~ factor(clade, levels = c("North", "South", "Coast")), nrow = 1) +
    scale_colour_manual(values = GROUP, guide = "none") + scale_shape_manual(values = c("North anc" = 16, "North der" = 1, "South anc" = 15, "South der" = 0, "Coast anc" = 17, "Coast der" = 2), guide = "none") +
    scale_y_continuous(expand = expansion(c(0.05, 0.15))) + labs(x = NULL, y = "Local migration\nlog10(w / mean w)") + theme_ch4(B) + small8
  (pA | pB) + plot_layout(widths = c(1.2, 1)) + plot_annotation(title = ttl, tag_levels = "A") & theme(plot.title = element_text(size = 9), plot.tag = element_text(face = "bold", size = 10))
}
for (k in names(R)) { ttl <- if (k == "selected") "FEEMS CV-selected fit (lambda 100, lambda_q 1e4; Fig 1B)" else "FEEMS lambda 20, lambda_q 0.1 (sensitivity)"
  p <- fig(R[[k]], ttl)
  ggsave(file.path(O, paste0("figures/feems_local_migration_", k, ".png")), p, width = 7.5, height = 3.2, dpi = 300, device = agg_png, bg = "white")
  ggsave(file.path(O, paste0("figures/feems_local_migration_", k, ".pdf")), p, width = 7.5, height = 3.2, device = grDevices::cairo_pdf) }
cat("done\n")
