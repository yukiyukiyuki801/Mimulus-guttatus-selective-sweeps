# S1 Fig "Sampling and non-guttatus filtering". Reads existing outputs read-only.
# Sample table: iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv (final_classification).
# Screen (final_classification_summary.txt): a TBD sample is non-guttatus if PCA OR fastmixture calls it non-guttatus; "large variation;
#   removed" without a species call = large_variation; 16 OSO forced to contamination (later 5 more contaminants found on the tree).
# A  map of all 939 samples by final classification.
# B  PCA of all 939 (plink, merged 939-sample VCF, 226,743 sites; salinity_scratch_archive_20260712/redo_new_vcf_939/pca_salinity).
# C  fastmixture K = 12 ancestry of all 939, assembled from the seven screen runs: each run = all 173 reference samples + the TBD samples
#    of one geographic zone (arctic, coast N/S, inland N/S, mountain N/S); components carry the run's species labels
#    (k12_consistent_species_colors/*.component_mapping.tsv; revised 7 Dec 2026). TBD samples from their one run; references = mean over the 7 runs.
# D  fastmixture cross-validation error, K = 2-15, 10 seeds per K, 667 guttatus (fastmixture_shared_snps_10rep; 120,365 4-fold LD-pruned SNPs).
# E  TESS3 vs fastmixture K = 3 ancestry for the 662 guttatus (population_structure/tess3_k3_fastmixture_comparison_20261108).
# Run: module load R/4.4.1-foss-2022b; Rscript software/S1_sampling_filtering.R
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg); library(sf); library(rnaturalearth)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
source(file.path(O, "style/ch4_palette.R"))
B <- 8
R9 <- file.path(F, "salinity_scratch_archive_20260712/redo_new_vcf_939")
m <- read.csv(file.path(F, "iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv"))
LAB <- c(guttatus = "M. guttatus", NAS = "M. nasutus", TILI = "M. tilingii", GLAUC = "M. glaucescens", CORALLINUS = "M. corallinus",
         MINOR = "M. minor", CAESPITOSA = "M. caespitosa", N_DECORUS = "M. decorus (N)", S_DECORUS = "M. decorus (S)",
         "N_DECORUS/S_DECORUS" = "M. decorus (N/S)", large_variation = "Large variation", contamination = "Contamination")
CCOL <- c("M. guttatus" = "grey72", "M. nasutus" = SPECIES[["nasutus"]], "M. tilingii" = SPECIES[["tilingii"]], "M. glaucescens" = SPECIES[["glaucescens"]],
          "M. corallinus" = SPECIES[["corallinus"]], "M. minor" = "#332288", "M. caespitosa" = SPECIES[["caespitosa"]],
          "M. decorus (N)" = SPECIES[["N. decorus"]], "M. decorus (S)" = SPECIES[["S. decorus"]], "M. decorus (N/S)" = "#B07AA1",
          "Large variation" = "black", "Contamination" = "black")
CSHP <- c(setNames(rep(21, 10), names(CCOL)[1:10]), "Large variation" = 2, "Contamination" = 4)
m$cls <- factor(LAB[m$final_classification], levels = LAB)
# 9 Dec 2026 (user): distinguish reference samples with a prior species identification (Spp != TBD; 173, all kept their species)
# from samples classified in this study (Spp == TBD).
m$ref <- m$Spp != "TBD"
m$shk <- ifelse(m$final_classification %in% c("large_variation", "contamination"), as.character(LAB[m$final_classification]),
                ifelse(m$ref, "Reference (species known)", "Classified in this study"))
SHK <- c("Classified in this study" = 21, "Reference (species known)" = 22, "Large variation" = 2, "Contamination" = 4)
cnt <- table(m$cls); m$clsn <- factor(paste0(m$cls, " (", cnt[as.character(m$cls)], ")"), levels = paste0(levels(m$cls), " (", cnt[levels(m$cls)], ")"))
COLN <- setNames(CCOL[levels(m$cls)], levels(m$clsn)); SHPN <- setNames(CSHP[levels(m$cls)], levels(m$clsn))
small <- theme(text = element_text(size = B), axis.text = element_text(size = B), legend.text = element_text(size = B), legend.title = element_text(size = B))

# ---- A map ----
proj <- "+proj=aea +lat_1=20 +lat_2=60 +lat_0=40 +lon_0=-130 +datum=WGS84 +units=m +no_defs"
world <- ne_countries(scale = 50, returnclass = "sf"); world <- world[world$continent == "North America", ]; world <- st_make_valid(st_transform(world, proj))
xy <- st_coordinates(st_transform(st_as_sf(m, coords = c("Long", "Lat"), crs = 4326), proj)); m$x <- xy[, 1]; m$y <- xy[, 2]
set.seed(20261207); m$xj <- m$x + rnorm(nrow(m), 0, 9000); m$yj <- m$y + rnorm(nrow(m), 0, 9000)
ord <- m[order(m$cls != "M. guttatus"), ]
pA <- ggplot() + geom_sf(data = world, fill = "grey96", colour = "grey60", linewidth = 0.15) +
  geom_point(data = ord, aes(xj, yj, fill = clsn, colour = clsn, shape = shk, size = cls == "M. guttatus"), stroke = 0.3) +
  scale_fill_manual(values = COLN, name = NULL) + scale_colour_manual(values = setNames(ifelse(names(COLN) == levels(m$clsn)[1], "grey45", ifelse(SHPN %in% c(2, 4), "black", "grey15")), names(COLN)), name = NULL) +
  scale_shape_manual(values = SHK, breaks = names(SHK)[1:2], name = NULL) + scale_size_manual(values = c(`TRUE` = 0.9, `FALSE` = 1.5), guide = "none") +
  coord_sf(crs = st_crs(proj), xlim = range(m$x) + c(-1.5e5, 1.5e5), ylim = range(m$y) + c(-1.5e5, 1.5e5), expand = FALSE) + labs(x = NULL, y = NULL) +
  guides(fill = guide_legend(override.aes = list(size = 1.8, shape = unname(ifelse(SHPN %in% c(2, 4), SHPN, 21))), ncol = 1, order = 1), colour = guide_legend(order = 1),
         shape = guide_legend(override.aes = list(size = 1.8, fill = "white", colour = "grey15"), ncol = 1, order = 2)) + theme_ch4(B) + small +
  theme(panel.background = element_rect(fill = "white"), axis.text = element_text(size = B), legend.key.size = unit(0.3, "cm"),
        legend.spacing.y = unit(0, "cm"), legend.box.margin = margin(0, 0, 0, -6), legend.margin = margin(0, 0, 0, 0))

# ---- B PCA ----
e <- read.table(file.path(R9, "pca_salinity/salinity_overlap_max20missing.plink.eigenvec"), header = TRUE, comment.char = "")
ev <- scan(file.path(R9, "pca_salinity/salinity_overlap_max20missing.plink.eigenval"), quiet = TRUE); pv <- 100 * ev / sum(ev)
e$clsn <- m$clsn[match(e$IID, m$BAM)]; e$cls <- m$cls[match(e$IID, m$BAM)]; e$shk <- m$shk[match(e$IID, m$BAM)]; e <- e[order(e$cls != "M. guttatus"), ]
pcp <- function(a, b) ggplot(e, aes(.data[[a]], .data[[b]], fill = clsn, colour = clsn, shape = shk)) +
  geom_point(aes(size = cls == "M. guttatus"), stroke = 0.3) + scale_fill_manual(values = COLN, guide = "none") +
  scale_colour_manual(values = setNames(ifelse(names(COLN) == levels(m$clsn)[1], "grey45", ifelse(SHPN %in% c(2, 4), "black", "grey15")), names(COLN)), guide = "none") +
  scale_shape_manual(values = SHK, guide = "none") + scale_size_manual(values = c(`TRUE` = 0.7, `FALSE` = 1.1), guide = "none") +
  labs(x = sprintf("%s (%.1f%% of top 10)", a, pv[as.integer(sub("PC", "", a))]), y = sprintf("%s (%.1f%% of top 10)", b, pv[as.integer(sub("PC", "", b))])) +
  theme_ch4(B) + small + theme(axis.text = element_text(size = B))
pB <- pcp("PC1", "PC2") / pcp("PC3", "PC4")

# ---- C fastmixture K12, all 939 ----
# Revised 7 Dec 2026 (user request): components carry the user's own screen labels (k12_consistent_species_colors/<zone>.K12.component_mapping.tsv),
# the labels shown by the classifier (classify_tbd_with_new_rules.py, GROUPS = the same seven zones). Within each run every label occurs once,
# so Q is summed per label; references = mean over the 7 runs, TBD samples = their own zone run.
# Label-vs-reference check (results/S1_fastmixture_K12_mapping_label_vs_reference_check.tsv): TILI and S_DECORUS references never have the
# TILI / S_DECORUS-labelled component as their main component (TILI refs sit on MINOR- or CAESPITOSA-labelled components); labels kept unchanged.
Z <- file.path(R9, "fastmixture_salinity"); zones <- readLines(file.path(Z, "groups.txt"))
COMP <- c("NORTH", "NORTH_SIERRA", "SOUTH", "SOUTH_SIERRA", "NAS", "TILI", "MINOR", "CAESPITOSA", "GLAUC", "CORALLINUS", "N_DECORUS", "S_DECORUS")
QL <- lapply(zones, function(z) {
  fam <- read.table(file.path(Z, z, paste0(z, ".fam"))); q <- as.matrix(read.table(file.path(Z, z, paste0(z, ".K12.s42.Q")))); rownames(q) <- fam$V2
  mp <- read.delim(file.path(Z, "k12_consistent_species_colors", paste0(z, ".K12.component_mapping.tsv")))
  lab <- mp$assigned_label[order(mp$component_index)]; stopifnot(length(lab) == 12, setequal(lab, COMP))
  out <- sapply(COMP, function(k) rowSums(q[, lab == k, drop = FALSE])); rownames(out) <- fam$V2; out })
names(QL) <- zones
ref <- m$BAM[m$Spp != "TBD"]
Qref <- Reduce(`+`, lapply(QL, function(q) q[ref, ])) / length(QL)
Qtbd <- do.call(rbind, lapply(zones, function(z) { q <- QL[[z]]; q[!(rownames(q) %in% ref), , drop = FALSE] }))
Q <- rbind(Qref, Qtbd); stopifnot(nrow(Q) == 939, setequal(rownames(Q), m$BAM))
qd <- data.frame(BAM = rownames(Q), Q, check.names = FALSE); qd$cls <- m$cls[match(qd$BAM, m$BAM)]
qd$dom <- COMP[max.col(Q)]; qd$domq <- apply(Q, 1, max); qd$ref <- m$ref[match(qd$BAM, m$BAM)]
qd <- qd[order(qd$cls, !qd$ref, match(qd$dom, COMP), -qd$domq), ]; qd$pos <- seq_len(nrow(qd)) + 36 * (as.integer(qd$cls) - 1)   # 9 Dec: references first within each group   # 8 Dec 2026: wider gaps so the three decorus labels do not overlap
write.table(qd, file.path(O, "results/S1_fastmixture_K12_user_labels_per_sample.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ql <- do.call(rbind, lapply(COMP, function(k) data.frame(pos = qd$pos, comp = k, q = qd[[k]])))
ql$comp <- factor(ql$comp, levels = rev(COMP))
KCOL <- c(NORTH = "#08519C", NORTH_SIERRA = "#4292C6", SOUTH = "#99000D", SOUTH_SIERRA = "#EF6548", NAS = SPECIES[["nasutus"]],
          TILI = SPECIES[["tilingii"]], MINOR = "#332288", CAESPITOSA = SPECIES[["caespitosa"]], GLAUC = SPECIES[["glaucescens"]],
          CORALLINUS = SPECIES[["corallinus"]], N_DECORUS = SPECIES[["N. decorus"]], S_DECORUS = SPECIES[["S. decorus"]])
KLAB <- c(NORTH = "guttatus North", NORTH_SIERRA = "guttatus North Sierra", SOUTH = "guttatus South", SOUTH_SIERRA = "guttatus South Sierra",
          NAS = "nasutus", TILI = "tilingii", MINOR = "minor", CAESPITOSA = "caespitosa", GLAUC = "glaucescens", CORALLINUS = "corallinus",
          N_DECORUS = "decorus N", S_DECORUS = "decorus S")
gl <- aggregate(pos ~ cls, qd, function(x) c(min(x), max(x))); gl <- data.frame(cls = gl$cls, a = gl$pos[, 1], b = gl$pos[, 2])
gl$lab <- c("M. guttatus" = "guttatus", "M. nasutus" = "nasutus", "M. tilingii" = "tilingii", "M. glaucescens" = "glauc.", "M. corallinus" = "coral.",
            "M. minor" = "minor", "M. caespitosa" = "caesp.", "M. decorus (N)" = "dec. N", "M. decorus (S)" = "dec. S", "M. decorus (N/S)" = "dec. N/S",
            "Large variation" = "large var.", "Contamination" = "contam.")[as.character(gl$cls)]
dc <- gl$cls %in% c("M. decorus (N)", "M. decorus (S)", "M. decorus (N/S)"); gl$mid <- (gl$a + gl$b) / 2   # 8 Dec 2026 (user): each decorus group labelled separately
gl$n <- gl$b - gl$a + 1
st <- data.frame(pos = qd$pos, status = ifelse(qd$ref, "Reference (species known)", "Classified in this study"))
pC <- ggplot(ql, aes(pos, q, fill = comp)) + geom_col(width = 1, linewidth = 0) +
  geom_tile(data = st, aes(x = pos, y = -0.035, colour = status), height = 0.05, width = 1, fill = NA, linewidth = 0.25, inherit.aes = FALSE) +
  scale_colour_manual(values = c("Reference (species known)" = "black", "Classified in this study" = "grey80"), name = NULL) +
  geom_segment(data = gl, aes(x = a - 0.5, xend = b + 0.5, y = -0.085, yend = -0.085), inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = gl, aes(x = mid, y = -0.13, label = lab, angle = ifelse(n < 50 | cls == "M. decorus (N)", 90, 0), hjust = ifelse(n < 50 | cls == "M. decorus (N)", 1, 0.5)), vjust = ifelse(gl$n < 50 | gl$cls == "M. decorus (N)", 0.5, 1),
            inherit.aes = FALSE, size = (B) / 2.845) +
  scale_fill_manual(values = KCOL, labels = KLAB, breaks = COMP, name = "fastmixture K = 12\ncomponent (screen label)") +
  scale_y_continuous(breaks = c(0, 0.5, 1), expand = c(0, 0)) + scale_x_continuous(expand = c(0.005, 0)) +
  coord_cartesian(ylim = c(-0.62, 1), clip = "off") +
  labs(x = NULL, y = "Ancestry") +   # subtitle text moved to the caption (8 Dec 2026)
  guides(fill = guide_legend(ncol = 1, order = 1), colour = guide_legend(order = 2, override.aes = list(fill = c("grey80", "black"), linewidth = 0))) + theme_ch4(B) + small +
  theme(axis.line = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.key.size = unit(0.22, "cm"), plot.margin = margin(4, 4, 4, 14),
        legend.text = element_text(size = B), legend.title = element_text(size = B), plot.subtitle = element_text(size = B, lineheight = 0.95),
        legend.spacing.y = unit(0, "cm"))

# ---- D CV ----
cv <- read.delim(file.path(F, "fastmixture_shared_snps_10rep/guttatus_4fold_ldpruned_667.10rep.all_replicates.tsv"))
cvm <- aggregate(cv_error ~ K, cv, mean)
pD <- ggplot(cv, aes(K, cv_error)) + geom_vline(xintercept = 3, colour = "grey85", linewidth = 2) +
  geom_jitter(width = 0.12, height = 0, size = 0.45, colour = "grey55") + geom_line(data = cvm, linewidth = 0.4) + geom_point(data = cvm, size = 1) +
  annotate("text", x = 3.4, y = max(cv$cv_error), label = "K = 3 used for\nclade-level ancestry", hjust = 0, vjust = 1, size = (B) / 2.845, lineheight = 0.9) +
  scale_x_continuous(breaks = c(2, 5, 10, 15)) + labs(x = "K", y = "Cross-validation error", subtitle = "fastmixture, 667 guttatus, 10 seeds per K") +
  theme_ch4(B) + small + theme(plot.subtitle = element_text(size = B))

# ---- E TESS3 vs fastmixture ----
TS <- file.path(F, "population_structure/tess3_k3_fastmixture_comparison_20261108/results")
ti <- read.delim(file.path(TS, "TESS3_K3_individual_ancestry_aligned.tsv")); td <- read.delim(file.path(TS, "TESS3_fastmixture_Q_difference.tsv"))
td <- td[match(ti$IID, td$IID), ]
CN <- c(C01 = "South", C02 = "North", C03 = "Coast")
ed <- do.call(rbind, lapply(names(CN), function(k) data.frame(comp = CN[[k]], tess = ti[[k]], fm = ti[[k]] - td[[paste0("TESS3_minus_fastmixture_", k)]])))
ed$comp <- factor(ed$comp, levels = c("North", "South", "Coast"))
st <- do.call(rbind, lapply(levels(ed$comp), function(k) { z <- ed[ed$comp == k, ]
  data.frame(comp = factor(k, levels = levels(ed$comp)), lab = sprintf("%s\nr = %.2f, mean |d| = %.2f", k, cor(z$tess, z$fm), mean(abs(z$tess - z$fm)))) }))
pE <- ggplot(ed, aes(fm, tess, colour = comp)) + geom_abline(linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_point(size = 0.4, alpha = 0.6) +
  facet_wrap(~ comp, nrow = 1, labeller = as_labeller(setNames(st$lab, as.character(st$comp)))) + scale_colour_manual(values = CLADE, guide = "none") + coord_equal() +
  scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) + scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
  labs(x = "fastmixture K = 3 ancestry", y = "TESS3 K = 3 ancestry", subtitle = "662 guttatus, same SNPs; |d| = |TESS3 - fastmixture|") + theme_ch4(B) + small +
  theme(plot.subtitle = element_text(size = B), panel.spacing = unit(0.25, "cm"), strip.text = element_text(size = B, lineheight = 0.95))

W <- function(p) wrap_elements(full = p)
fig <- ((W(pA) | W(pB)) + plot_layout(widths = c(1.65, 1))) / W(pC) / ((W(pD) | W(pE)) + plot_layout(widths = c(1, 1.5))) +
  plot_layout(heights = c(3.3, 2.1, 1.8)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10, family = "Helvetica"))
OUTD <- Sys.getenv("OUTD", file.path(O, "figures")); ggsave(file.path(OUTD, "S1_Fig_sampling_filtering.png"), fig, width = 7.5, height = 8.75, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(OUTD, "S1_Fig_sampling_filtering.pdf"), fig, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
print(table(m$cls)); print(cvm); print(st)
