#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[[1]] else "/home/ps2327/ycga_work/mimulus/ch4"

annot_file <- file.path(
  root,
  "iqtree_plus_porch",
  "clade_annotation",
  "herodotools_lineages",
  "iqtree_herodotools_sample_lineage_annotation.tsv"
)
out_dir <- file.path(root, "enm", "occurrences_lineage_no_thin")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

min_samples <- as.integer(Sys.getenv("LINEAGE_ENM_MIN_SAMPLES", "7"))

annot <- read.delim(annot_file, check.names = FALSE, stringsAsFactors = FALSE)
needed <- c("BAM", "PopCode", "Long", "Lat", "final_classification", "lineage_clade")
missing <- setdiff(needed, names(annot))
if (length(missing) > 0) stop("Missing columns: ", paste(missing, collapse = ", "), call. = FALSE)

occ <- annot[
  annot$final_classification == "guttatus" &
    !is.na(annot$lineage_clade) & annot$lineage_clade != "" &
    is.finite(as.numeric(annot$Long)) & is.finite(as.numeric(annot$Lat)),
  needed,
  drop = FALSE
]
occ$Long <- as.numeric(occ$Long)
occ$Lat <- as.numeric(occ$Lat)

sample_counts <- sort(table(occ$lineage_clade), decreasing = TRUE)
sample_counts_df <- data.frame(
  clade = names(sample_counts),
  n_samples = as.integer(sample_counts),
  include_enm = as.integer(sample_counts) >= min_samples,
  stringsAsFactors = FALSE
)
write.table(sample_counts_df, file.path(out_dir, "lineage_enm_sample_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

included <- sample_counts_df$clade[sample_counts_df$include_enm]
excluded <- sample_counts_df$clade[!sample_counts_df$include_enm]

occ_out <- occ[occ$lineage_clade %in% included, , drop = FALSE]
occ_out <- occ_out[!duplicated(occ_out[, c("BAM", "lineage_clade", "Long", "Lat")]), , drop = FALSE]
out <- data.frame(
  SequenceNa = occ_out$BAM,
  PopID = occ_out$PopCode,
  PopCode = occ_out$PopCode,
  Long = occ_out$Long,
  Lat = occ_out$Lat,
  clade = occ_out$lineage_clade,
  Occurrence = 1L,
  stringsAsFactors = FALSE
)
write.csv(out, file.path(out_dir, "lineage_enm_occurrences_no_thin_min7_samples.csv"),
          row.names = FALSE)

qc <- data.frame(
  metric = c(
    "min_samples",
    "n_input_guttatus_samples",
    "n_included_clades",
    "n_excluded_clades",
    "n_occurrence_rows_no_thin",
    "included_clades",
    "excluded_clades"
  ),
  value = c(
    min_samples,
    nrow(occ),
    length(included),
    length(excluded),
    nrow(out),
    paste(included, collapse = ","),
    paste(excluded, collapse = ",")
  )
)
write.table(qc, file.path(out_dir, "lineage_enm_occurrences_no_thin_qc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

print(qc)
