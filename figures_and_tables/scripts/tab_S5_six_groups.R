# S1 Table (was Table 1), the six focal groups.
# Sources: selection_scans/six_focal_groups/samples/final_six_focal_groups.popmap.tsv (membership, via the cross-type audit table),
# selection_scans/sample_crosstype_audit_20261203/results/six_group_sample_crosstype.tsv (cross type per plant),
# iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv (coordinates, PopCode).
source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
ct <- read.delim(file.path(F, "selection_scans/sample_crosstype_audit_20261203/results/six_group_sample_crosstype.tsv"))
md <- read.csv(file.path(F, "iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv"))
pm <- read.delim(file.path(F, "selection_scans/six_focal_groups/samples/final_six_focal_groups.popmap.tsv"), header = FALSE)
stopifnot(setequal(paste(pm$V1, pm$V2), paste(ct$BAM, ct$group)))
d <- merge(ct, md[, c("BAM", "Lat", "Long")], by = "BAM"); stopifnot(nrow(d) == 131, !anyNA(d$Lat))
d$ct <- ifelse(d$cross_type == "Field", "Field", ifelse(d$cross_type == "Crossed", "Outcrossed", ifelse(d$cross_type == "G1", "G1", "G2+")))
rng <- function(v) sprintf("%.1f to %.1f", min(v), max(v))
t1 <- do.call(rbind, lapply(names(GL), function(g) { z <- d[d$group == g, ]; n <- table(factor(z$ct, levels = c("Field", "Outcrossed", "G1", "G2+")))
  data.frame(Clade = sub(" .*", "", GL[[g]]), Group = sub(".* ", "", GL[[g]]), "Tree node" = sub("^[a-z]+_[a-z]+_", "", g),
             Plants = nrow(z), Sites = length(unique(z$PopCode)), Field = n[["Field"]], Outcrossed = n[["Outcrossed"]], G1 = n[["G1"]], "G2+" = n[["G2+"]],
             "Latitude (°N)" = rng(z$Lat), "Longitude (°W)" = rng(-z$Long), check.names = FALSE) }))
write_tab(t1, "T_six_groups", "<NUM> Table. The six focal groups.",
  c("Plants: diploid individuals sequenced (two haplotypes each). Sites: sampling locations (PopCode).",
    "Field: wild-collected plant; Outcrossed: lab cross between plants; G1: first-generation lab selfed; G2+: two or more generations of lab selfing (including old inbred lines).",
    "Tree node: node of the 662-sample IQ-TREE that defines the group (S2 Fig); South ancestral excludes the SCH site."))
print(t1)
