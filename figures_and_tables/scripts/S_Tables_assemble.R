# assemble tables/tabs/<id>.tsv into tables/S_Tables.xlsx, one tab per table, no sub-tables.
# Numbering comes only from tables/order.txt (one id per line, in order of first citation); "<NUM>" in each title becomes "S<k>".
# A first "Contents" tab lists every table. Tabs present but not in order.txt are reported and skipped.
source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
# 17 Dec 2026: author asks for no colons in prose; notes lines of the form "Label: definition" become "Label = definition",
# and colons inside sentences are rephrased below. The notes files and table scripts are left unchanged.
cc <- function(x) {
  fx <- c("(samples_hutchinson.xlsx): NewSequences" = "(samples_hutchinson.xlsx), NewSequences",
    "sweep windows: stricter (1%) tails and high dxy." = "sweep windows, with stricter (1%) tails and high dxy.",
    "equals or descends from:" = "equals or descends from one of the terms below.",
    "Phenylprop./UV: GO" = "Phenylprop./UV = GO",
    "of genes in sweep windows: terms supported by" = "of genes in sweep windows, for terms supported by",
    "30% callable): hard / soft / ambiguous (3-fold rule)" = "30% callable), typed hard / soft / ambiguous (3-fold rule)",
    "used for the SLiM simulations: parameters of the selected model." = "used for the SLiM simulations, with parameters of the selected model.",
    "SNPable-masked): medians per individual" = "SNPable-masked) are medians per individual",
    "two classes were removed: large ancestry" = "two classes were removed, large ancestry",
    "Sweep set: 'all' = any type" = "Sweep set 'all' = any type",
    "Sweep sets: diPloSHIC =" = "In the sweep sets, diPloSHIC =",
    "Model comparison (ranges of one region, 3 starts each): DEC" = "In the model comparison (ranges of one region, 3 starts each), DEC",
    "Classifier input: pi and Tajima's D" = "pi and Tajima's D",
    "In Fig 6B: one row" = "In Fig 6B, one row",
    "Not repeated here: diPloSHIC windows" = "Not repeated here are diPloSHIC windows",
    "HaploSweep: significant SNPs have" = "For HaploSweep, significant SNPs have",
    "Frontier minus core, 1,000 bootstraps over 1-Mb blocks (all window types):" = "Frontier minus core differences below use 1,000 bootstraps over 1-Mb blocks (all window types).",
    "Frontier minus core median s recent, 1,000 bootstraps over 1-Mb blocks:" = "Frontier minus core differences in median s recent below use 1,000 bootstraps over 1-Mb blocks.",
    "Group comparisons use the two-epoch s recent (1,000 bootstraps over 1-Mb blocks):" = "Group comparisons below use the two-epoch s recent (1,000 bootstraps over 1-Mb blocks).")
  for (k in names(fx)) x <- gsub(k, fx[[k]], x, fixed = TRUE)
  x <- gsub("(^|\\. |; |, |\\()([^.:;()]{1,60}?(?:\\([^()]*\\))?[^.:;()]{0,20}?): ", "\\1\\2 = ", x, perl = TRUE)
  x
}
id <- readLines(file.path(TD, "order.txt")); id <- id[nzchar(id) & !grepl("^#", id)]
# 8 Dec 2026: files are tabs/S<k>_Table_<name>.tsv (see num_file in table_helpers.R)
fid <- sapply(id, function(i) num_file(i, "Table")$file)
have <- sub("\\.tsv$", "", list.files(file.path(TD, "tabs"), pattern = "\\.tsv$"))
if (length(setdiff(have, fid))) message("tab files not in order.txt (skipped): ", paste(setdiff(have, fid), collapse = ", "))
miss <- setdiff(fid, have); if (length(miss)) message("listed but missing (rerun its script): ", paste(miss, collapse = ", "))
id <- unname(fid[fid %in% have])
tab <- paste0("S", seq_along(id))
wb <- createWorkbook(); hs <- createStyle(textDecoration = "bold", border = "bottom", wrapText = TRUE, valign = "top")
nts <- lapply(id, function(i) { x <- cc(readLines(file.path(TD, "tabs", paste0(i, ".notes.txt")))); stopifnot(!grepl("<NUM>", x[1])); x })
for (k in seq_along(id)) stopifnot(startsWith(nts[[k]][1], paste0(tab[k], " Table.")))
addWorksheet(wb, "Contents"); writeData(wb, "Contents", data.frame(Tab = tab, Title = sapply(nts, `[`, 1)), headerStyle = hs)
setColWidths(wb, "Contents", 1:2, c(8, 120))
for (k in seq_along(id)) {
  x <- read.delim(file.path(TD, "tabs", paste0(id[k], ".tsv")), check.names = FALSE, colClasses = "character", na.strings = character())
  for (j in seq_along(x)) { v <- x[[j]]; if (all(v == "" | !is.na(suppressWarnings(as.numeric(v))))) x[[j]] <- suppressWarnings(as.numeric(v)) }
  nt <- nts[[k]]; addWorksheet(wb, tab[k]); writeData(wb, tab[k], nt[1], startRow = 1); addStyle(wb, tab[k], createStyle(textDecoration = "bold"), rows = 1, cols = 1)
  writeData(wb, tab[k], x, startRow = 3, headerStyle = hs, keepNA = FALSE)
  if (length(nt) > 1) writeData(wb, tab[k], nt[-1], startRow = nrow(x) + 5)
  setColWidths(wb, tab[k], cols = seq_len(ncol(x)), widths = pmin(50, pmax(8, nchar(names(x)) + 2))); freezePane(wb, tab[k], firstActiveRow = 4)
}
saveWorkbook(wb, file.path(TD, "S_Tables.xlsx"), overwrite = TRUE)
write.table(data.frame(tab = tab, id = id, title = sapply(nts, `[`, 1)), file.path(TD, "S_Tables_contents.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(length(id), "tables written\n")

# ---- S Data files: tables/data/<id>.tsv numbered from tables/data_order.txt -> tables/S<k>_Data_<name>.xlsx (sheet Data + sheet Notes) ----
did <- readLines(file.path(TD, "data_order.txt")); did <- did[nzchar(did) & !grepl("^#", did)]
hd <- sub("\\.tsv$", "", list.files(file.path(TD, "data"), pattern = "\\.tsv$")); 
dfid <- sapply(did, function(i) num_file(i, "Data")$file); if (length(setdiff(hd, dfid))) message("data files not in data_order.txt: ", paste(setdiff(hd, dfid), collapse = ", ")); stopifnot(all(dfid %in% hd)); did <- unname(dfid); unlink(Sys.glob(file.path(TD, "S*_Data_*.xlsx")))
for (k in seq_along(did)) {
  x <- read.delim(file.path(TD, "data", paste0(did[k], ".tsv")), check.names = FALSE)
  nt <- cc(readLines(file.path(TD, "data", paste0(did[k], ".notes.txt")))); stopifnot(startsWith(nt[1], paste0("S", k, " Data.")))
  w <- createWorkbook(); addWorksheet(w, "Data"); writeData(w, "Data", x, headerStyle = hs, keepNA = FALSE); freezePane(w, "Data", firstActiveRow = 2)
  addWorksheet(w, "Notes"); writeData(w, "Notes", nt, colNames = FALSE)
  saveWorkbook(w, file.path(TD, paste0(did[k], ".xlsx")), overwrite = TRUE)
  cat(sprintf("S%d Data: %s (%d rows)\n", k, did[k], nrow(x)))
}

# ---- table and data captions (title + notes), for the manuscript (8 Dec 2026) ----
cap <- c("# S Table and S Data captions (generated by software/S_Tables_assemble.R from the notes files; edit the table scripts, not this file)", "")
for (k in seq_along(id)) cap <- c(cap, paste0("**", nts[[k]][1], "**"), if (length(nts[[k]]) > 1) nts[[k]][-1], "")
for (k in seq_along(did)) { nt <- cc(readLines(file.path(TD, "data", paste0(did[k], ".notes.txt")))); cap <- c(cap, paste0("**", nt[1], "**"), nt[-1], "") }
writeLines(cap, file.path(TD, "S_Tables_captions.md"))
