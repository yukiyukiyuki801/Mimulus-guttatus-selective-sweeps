# data file of all 939 sequenced samples (tables/data/D_samples.tsv) + short summary table T_sample_summary. Reads existing files read-only.
# Sources:
#   iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv  (sample metadata, final_classification, clades)
#   selection_scans/six_focal_groups/samples/final_six_focal_groups.popmap.tsv                (BAM -> focal group, 131 samples)
#   selection_scans/sample_crosstype_audit_20261203/results/all662_sample_crosstype.tsv (cross type, 662 guttatus)
# The 662-sample guttatus set = final_classification == "guttatus" (as in S1_sampling_filtering.R / fig1_overview.R; matches pca/pca_662_with_groups.tsv).
source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
m <- read.csv(file.path(F, "iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv"), stringsAsFactors = FALSE)
g <- read.delim(file.path(F, "selection_scans/six_focal_groups/samples/final_six_focal_groups.popmap.tsv"), header = FALSE, col.names = c("BAM", "group"))
ct <- read.delim(file.path(F, "selection_scans/sample_crosstype_audit_20261203/results/all662_sample_crosstype.tsv"), stringsAsFactors = FALSE)
pc <- read.delim(file.path(O, "pca/pca_662_with_groups.tsv"))
stopifnot(nrow(m) == 939, !anyDuplicated(m$BAM), nrow(g) == 131, all(g$BAM %in% m$BAM), nrow(ct) == 662, all(ct$BAM %in% m$BAM))
in662 <- m$final_classification == "guttatus"
stopifnot(sum(in662) == 662, setequal(m$BAM[in662], ct$BAM), setequal(m$BAM[in662], pc$IID))
CLS <- c(guttatus = "M. guttatus", NAS = "M. nasutus", TILI = "M. tilingii", GLAUC = "M. glaucescens", CORALLINUS = "M. corallinus",
         MINOR = "M. minor", CAESPITOSA = "M. caespitosa", N_DECORUS = "M. decorus (northern)", S_DECORUS = "M. decorus (southern)",
         "N_DECORUS/S_DECORUS" = "M. decorus (northern or southern)", large_variation = "Removed: large variation", contamination = "Removed: suspected contamination")
stopifnot(all(m$final_classification %in% names(CLS)))
clade <- c(northern = "North", coastal = "Coast", southern = "South")[m$iqtree_three_clade]
grp <- GL[g$group[match(m$BAM, g$BAM)]]
cr <- ct$cross_type[match(m$BAM, ct$BAM)]; cr[cr %in% ""] <- NA
# Contamination (7): 5 placed far from their population on the 667-sample tree (contamination_status = suspected_contamination); 2 from
# 16 OSO set to contamination by rule in the initial species screen (final_classification_summary.txt), never in the 667-sample panel.
gea <- read.delim(file.path(F, "population_diversity_662_corrected_4fold/merged50km_cladeaware_max20_min4.sample_metadata.tsv"))
gid <- sub("merged50km_cladeaware_max20_min4_", "", gea$population); gid <- paste0(c(northern = "North", southern = "South", coastal = "Coast")[sub("_.*", "", gid)], " ", sub(".*_0*", "", gid))
geap <- gid[match(m$BAM, gea$sample)]; stopifnot(sum(!is.na(geap)) == 559, all(in662[!is.na(geap)]))
excl <- ifelse(in662, NA, ifelse(m$final_classification == "contamination", "suspected contamination",
        ifelse(m$final_classification == "large_variation", "large ancestry/PCA variation (removed)", "non-guttatus taxon")))
src <- c(new = "NewSequences sheet", old = "OldSequences sheet (older sequenced lines)")[m$TypeSeq]
d <- data.frame(Sample = m$SequenceNa, BAM = m$BAM, `Population ID` = m$PopID, PopCode = m$PopCode, `GEA population` = geap,
                Latitude = round(m$Lat, 5), Longitude = round(m$Long, 5), `Sequencing batch` = src,
                `Original species ID` = m$original_species_identification, `Final classification` = unname(CLS[m$final_classification]),
                `In 662 guttatus set` = ifelse(in662, "yes", "no"), `Exclusion reason` = excl, Clade = unname(clade),
                `Focal group` = unname(grp), `Cross type` = cr, check.names = FALSE)
stopifnot(nrow(d) == 939, sum(!is.na(d$`Focal group`)) == 131, all(!is.na(d$Clade[in662])), all(is.na(d$Clade[!in662])),
          all(d$`In 662 guttatus set`[!is.na(d$`Focal group`)] == "yes"))
d <- d[order(d$`In 662 guttatus set` == "no", d$Clade, d$PopCode, d$Sample), ]
dir.create(file.path(TD, "data"), showWarnings = FALSE)
write.table(d, file.path(TD, "data", "D_samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
writeLines(c("<NUM> Data. All 939 sequenced samples.", c(
  "One row per sequenced sample (939). Sample = sequence name; BAM = alignment file used in all analyses.",
  "Population ID = sampling-site ID; PopCode = site code. GEA population = one of the 55 populations used for the GEA (sites of one clade within 50 km merged, split above 20 plants, kept with >= 4 plants; S13 Fig); blank = not used in the GEA.",
  "Sequencing batch: sample-sheet source (samples_hutchinson.xlsx): NewSequences or OldSequences (older sequenced lines, including published SRA and older lab lines).",
  "Original species ID = species name recorded at collection (TBD = not identified). Final classification = species after PCA/fastmixture ancestry checks and the phylogeny.",
  "In 662 guttatus set = M. guttatus samples kept for all guttatus analyses (final classification M. guttatus). Removed samples give the reason in Exclusion reason.",
  "Clade = North, Coast or South from the per-sample IQ-TREE tree (4-fold, LD-pruned SNPs; rooted with Porch); only for the 662.",
  "Focal group = one of the six ancestral/derived groups (131 samples) used for demography and sweep scans; blank otherwise.",
  "Cross type = Field, Crossed, G1-G7 (generations of selfing), Inbred, Selfed G2+ (old lab line) or other codes as recorded (F), from the sample sheet with user updates of 4 Dec 2026; blank = unknown or not recorded (non-guttatus samples were not audited).")), file.path(TD, "data", "D_samples.notes.txt"))
finish_data("D_samples")

# ---- short summary table: counts by final classification, clade and focal group ----
summ <- function(lab, sel) data.frame(Category = lab, Samples = sum(sel), Sites = length(unique(d$PopCode[sel])), `GEA populations` = length(unique(na.omit(d$`GEA population`[sel]))),
  `NewSequences sheet` = sum(sel & d$`Sequencing batch` == "NewSequences sheet"), `OldSequences sheet` = sum(sel & d$`Sequencing batch` != "NewSequences sheet"), check.names = FALSE)
s <- rbind(summ("All sequenced samples", rep(TRUE, nrow(d))),
  do.call(rbind, lapply(unname(CLS), function(k) summ(paste0("Final classification: ", k), d$`Final classification` == k))),
  summ("M. guttatus 662 set", d$`In 662 guttatus set` == "yes"),
  do.call(rbind, lapply(c("North", "Coast", "South"), function(k) summ(paste0("662 set, clade: ", k), d$Clade %in% k))))
stopifnot(s$Samples[1] == 939, sum(s$Samples[2:13]) == 939, s$Samples[14] == 662, sum(s$Samples[15:17]) == 662)
write_tab(s, "T_sample_summary", "<NUM> Table. Sequenced samples by species classification and clade.", c(
  "Counts of the 939 sequenced samples (full list in S1 Data). Sites = distinct sampling sites (PopCode); GEA populations = the 55 populations used for the GEA (S13 Fig) represented.",
  "Final classification = species after PCA/fastmixture ancestry checks and the phylogeny; two classes were removed: large ancestry variation (36) and suspected contamination (7; genotype or tree placement inconsistent with the sampling site).",
  "The 662 M. guttatus samples are split into North, Coast and South clades from the per-sample IQ-TREE tree; the six focal groups (131 samples; S5 Table) are subsets of these clades.",
  "NewSequences / OldSequences = sample-sheet source (samples_hutchinson.xlsx); OldSequences are older sequenced lines, including published SRA lines."))
