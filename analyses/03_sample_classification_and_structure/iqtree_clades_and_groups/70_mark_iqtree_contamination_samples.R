#!/usr/bin/env Rscript

base_dir <- "/home/ps2327/ycga_work/mimulus/ch4"
annotation_file <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv")
assignment_file <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/iqtree_porch_topology_clade_assignments.tsv")
three_clade_assignment_file <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/three_clade_coastal/iqtree_three_clade_coastal_assignments.tsv")
out_dir <- file.path(base_dir, "iqtree_plus_porch/clade_annotation")

contamination_samples <- data.frame(
  BAM = c(
    "035-1_304_273_S177_L001_clean_q20_sorted_dedup_abra2.bam",
    "231-2_S35_L001_clean_q20_sorted_dedup_abra2.bam",
    "106-1_082_111_S15_L001_clean_q20_sorted_dedup_abra2.bam",
    "245-1_S65_L002_clean_q20_sorted_dedup_abra2.bam",
    "259-1_063_130_S33_L001_clean_q20_sorted_dedup_abra2.bam"
  ),
  PopCode = c("PAR", "IM", "ICE", "Hoh", "Deer Creek"),
  contamination_note = "suspected_contamination_geographic_phylogeny_outlier",
  stringsAsFactors = FALSE
)

mark_table <- function(x) {
  if (!"BAM" %in% names(x)) {
    stop("Table is missing BAM column")
  }
  idx <- match(x$BAM, contamination_samples$BAM)
  hit <- !is.na(idx)

  if (!"guttatus_exclusion_reason" %in% names(x)) {
    x$guttatus_exclusion_reason <- NA_character_
  }
  if (!"contamination_status" %in% names(x)) {
    x$contamination_status <- NA_character_
  }
  if (!"previous_final_classification" %in% names(x)) {
    x$previous_final_classification <- NA_character_
  }

  if ("final_classification" %in% names(x)) {
    needs_previous <- hit & (is.na(x$previous_final_classification) | x$previous_final_classification == "")
    x$previous_final_classification[needs_previous] <- x$final_classification[needs_previous]
    x$previous_final_classification[hit & x$BAM %in% contamination_samples$BAM] <- "guttatus"
    x$final_classification[hit] <- "contamination"
  }
  x$contamination_status[hit] <- "suspected_contamination"
  x$guttatus_exclusion_reason[hit] <- contamination_samples$contamination_note[idx[hit]]
  x
}

annotation <- read.csv(annotation_file, stringsAsFactors = FALSE, check.names = FALSE)
assignment <- read.delim(assignment_file, stringsAsFactors = FALSE, check.names = FALSE)

missing_annotation <- setdiff(contamination_samples$BAM, annotation$BAM)
missing_assignment <- setdiff(contamination_samples$BAM, assignment$BAM)
if (length(missing_annotation) > 0) {
  stop("Contamination samples missing from annotation: ", paste(missing_annotation, collapse = ", "))
}
if (length(missing_assignment) > 0) {
  stop("Contamination samples missing from assignment: ", paste(missing_assignment, collapse = ", "))
}

annotation <- mark_table(annotation)
assignment <- mark_table(assignment)
three_clade_cols <- intersect(
  c("BAM", "PopCode", "Long", "Lat", "iqtree_topology_group", "iqtree_major_clade",
    "iqtree_three_clade", "final_classification", "previous_final_classification",
    "contamination_status", "guttatus_exclusion_reason"),
  names(assignment)
)
three_clade_assignment <- assignment[, three_clade_cols, drop = FALSE]

write.csv(annotation, annotation_file, row.names = FALSE, quote = TRUE)
write.table(assignment, assignment_file, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(three_clade_assignment, three_clade_assignment_file, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(
  contamination_samples,
  file.path(out_dir, "iqtree_suspected_contamination_samples.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

assignment_contam <- assignment[assignment$BAM %in% contamination_samples$BAM, , drop = FALSE]
usable_guttatus <- assignment[
  assignment$final_classification == "guttatus" &
    !assignment$BAM %in% contamination_samples$BAM,
  ,
  drop = FALSE
]
usable_three_clade_counts <- table(usable_guttatus$iqtree_three_clade)

cat("Marked suspected contamination samples:\n")
print(assignment_contam[, intersect(c("BAM", "PopCode", "final_classification", "previous_final_classification",
                                      "iqtree_major_clade", "iqtree_three_clade", "contamination_status",
                                      "guttatus_exclusion_reason"), names(assignment_contam)), drop = FALSE],
      row.names = FALSE)
cat("\nUsable guttatus IQ-TREE assignment samples after excluding contamination:", nrow(usable_guttatus), "\n")
cat("Usable guttatus three-clade counts:\n")
print(usable_three_clade_counts)
