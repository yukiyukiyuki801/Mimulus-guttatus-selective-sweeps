#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
base_dir <- if (length(args) >= 1) args[[1]] else getwd()
out_dir <- if (length(args) >= 2) args[[2]] else file.path(base_dir, "diversity_4fold_callable_no_maf_662")

annotation_file <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv")
remove_file <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/iqtree_remove5_contamination_removed_tips.tsv")
vcf_samples_file <- file.path(out_dir, "samples/hutchinson_unfiltered.samples.txt")

dir.create(file.path(out_dir, "samples"), recursive = TRUE, showWarnings = FALSE)

stop_if_missing <- function(path) {
  if (!file.exists(path)) stop("Missing required file: ", path, call. = FALSE)
}
invisible(lapply(c(annotation_file, remove_file, vcf_samples_file), stop_if_missing))

annot <- fread(annotation_file)
remove_tips <- fread(remove_file)
vcf_samples <- fread(vcf_samples_file, header = FALSE, col.names = "BAM")

required_annot <- c("BAM", "PopCode", "Long", "Lat", "final_classification", "iqtree_three_clade")
missing_annot <- setdiff(required_annot, names(annot))
if (length(missing_annot) > 0) {
  stop("Annotation is missing required columns: ", paste(missing_annot, collapse = ", "), call. = FALSE)
}
if (!"BAM" %in% names(remove_tips)) stop("Removal file must contain a BAM column.", call. = FALSE)

annot_keep <- annot[
  final_classification == "guttatus" &
    !BAM %in% remove_tips$BAM &
    !is.na(Long) & !is.na(Lat) &
    !duplicated(BAM)
]

missing_from_vcf <- annot_keep[!BAM %in% vcf_samples$BAM]
extra_vcf_guttatus_removed <- vcf_samples[BAM %in% remove_tips$BAM]
selected <- annot_keep[BAM %in% vcf_samples$BAM]

setorder(selected, BAM)
fwrite(selected[, .(BAM)], file.path(out_dir, "samples/guttatus_662.samples.txt"), sep = "\t", col.names = FALSE)
fwrite(selected, file.path(out_dir, "samples/guttatus_662.annotation.tsv"), sep = "\t")
fwrite(missing_from_vcf, file.path(out_dir, "samples/guttatus_662.annotation_missing_from_vcf.tsv"), sep = "\t")
fwrite(extra_vcf_guttatus_removed, file.path(out_dir, "samples/removed_five_found_in_vcf.tsv"), sep = "\t")

summary <- data.table(
  metric = c(
    "annotation_guttatus_after_remove5",
    "selected_samples_in_vcf",
    "annotation_samples_missing_from_vcf",
    "remove5_samples_found_in_vcf",
    "southern_samples",
    "coastal_samples",
    "northern_samples"
  ),
  value = c(
    nrow(annot_keep),
    nrow(selected),
    nrow(missing_from_vcf),
    nrow(extra_vcf_guttatus_removed),
    sum(selected$iqtree_three_clade == "southern", na.rm = TRUE),
    sum(selected$iqtree_three_clade == "coastal", na.rm = TRUE),
    sum(selected$iqtree_three_clade == "northern", na.rm = TRUE)
  )
)
fwrite(summary, file.path(out_dir, "samples/guttatus_662.sample_summary.tsv"), sep = "\t")

if (nrow(selected) != 662) {
  warning("Expected 662 retained samples but selected ", nrow(selected), ". Check sample summary before downstream analyses.")
}

message("Wrote corrected guttatus sample list: ", file.path(out_dir, "samples/guttatus_662.samples.txt"))
