# shared helpers for the paper tables. S Tables -> one .xlsx each (title row, table, notes);
# main-text tables -> .docx via flextable (Arial 9 pt). Every table is also written as .tsv for checking.
suppressPackageStartupMessages({library(openxlsx); library(flextable); library(officer)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204"); TD <- file.path(O, "tables")
GL <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core",
        south_der_node1194 = "South frontier", coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")
write_stable <- function(x, name, title, notes = character(), sheets = NULL) {
  # x: data.frame, or named list of data.frames (one sheet each)
  if (is.data.frame(x)) x <- setNames(list(x), "Table")
  wb <- createWorkbook(); hs <- createStyle(textDecoration = "bold", border = "bottom", wrapText = TRUE, valign = "top")
  for (s in names(x)) {
    addWorksheet(wb, s); writeData(wb, s, title, startRow = 1); addStyle(wb, s, createStyle(textDecoration = "bold"), rows = 1, cols = 1)
    writeData(wb, s, x[[s]], startRow = 3, headerStyle = hs)
    if (length(notes)) writeData(wb, s, notes, startRow = nrow(x[[s]]) + 5)
    setColWidths(wb, s, cols = seq_len(ncol(x[[s]])), widths = "auto"); freezePane(wb, s, firstActiveRow = 4)
    write.table(x[[s]], file.path(TD, paste0(name, if (length(x) > 1) paste0("_", s) else "", ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  }
  saveWorkbook(wb, file.path(TD, paste0(name, ".xlsx")), overwrite = TRUE)
}
write_mtable <- function(x, name, title, notes = character()) {
  ft <- flextable(x) |> font(fontname = "Arial", part = "all") |> fontsize(size = 9, part = "all") |> bold(part = "header") |>
    theme_booktabs() |> autofit() |> set_caption(title)
  if (length(notes)) ft <- add_footer_lines(ft, notes) |> fontsize(size = 8, part = "footer")
  doc <- read_docx() |> body_add_flextable(ft); print(doc, target = file.path(TD, paste0(name, ".docx")))
  write.table(x, file.path(TD, paste0(name, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}

# ---- 7 Dec 2026: all S Tables are tabs of one workbook (tables/S_Tables.xlsx). Each tab = tables/tabs/<id>.tsv + <id>.notes.txt
# (line 1 = title, following lines = notes). id = "S5A_fsc_parameters" etc.; the tab name is the part before the first "_".
# 8 Dec 2026: files carry their final number, read from tables/order.txt (tables) or tables/data_order.txt (data files):
# tabs/S<k>_Table_<name>.tsv/.notes.txt and data/S<k>_Data_<name>.tsv/.notes.txt; "<NUM>" in the title becomes "S<k>".
# Scripts still call tables by id (T_<name>, D_<name>); renumbering = edit the order file and rerun the script (stale copies removed).
num_file <- function(id, kind = c("Table", "Data")) {
  kind <- match.arg(kind); of <- file.path(TD, if (kind == "Table") "order.txt" else "data_order.txt")
  ids <- readLines(of); ids <- ids[nzchar(ids) & !grepl("^#", ids)]; nm <- sub("^[TD]_", "", id); k <- match(id, ids)
  list(k = k, file = if (is.na(k)) paste0("unnumbered_", kind, "_", nm) else sprintf("S%d_%s_%s", k, kind, nm), nm = nm)
}
.write_num <- function(x, id, title, notes, kind, dir) {
  nf <- num_file(id, kind); old <- Sys.glob(file.path(TD, dir, as.vector(outer(c("S*_", "unnumbered_"), c(".tsv", ".notes.txt"), function(a, b) paste0(a, kind, "_", nf$nm, b)))))
  old <- c(old, Sys.glob(file.path(TD, dir, paste0(id, c(".tsv", ".notes.txt"))))); unlink(old[!grepl(paste0("/", nf$file, "\\."), old)])
  if (!is.na(nf$k)) title <- sub("<NUM>", paste0("S", nf$k), title, fixed = TRUE)
  write.table(x, file.path(TD, dir, paste0(nf$file, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  writeLines(c(title, notes), file.path(TD, dir, paste0(nf$file, ".notes.txt")))
}
write_tab <- function(x, id, title, notes = character()) .write_num(x, id, title, notes, "Table", "tabs")
write_data <- function(x, id, title, notes = character()) .write_num(x, id, title, notes, "Data", "data")
# for scripts that write tables/data/<id>.tsv + .notes.txt directly: move them to the numbered name
finish_data <- function(id) {
  f <- file.path(TD, "data", paste0(id, ".tsv")); fn <- sub("\\.tsv$", ".notes.txt", f)
  x <- read.delim(f, check.names = FALSE, colClasses = "character", na.strings = character(), quote = ""); nt <- readLines(fn)
  write_data(x, id, nt[1], nt[-1])
}
to_cf <- function(x) { x <- as.character(x)   # old group labels (anc/der) -> core/frontier, as in style/ch4_palette.R
  x <- sub("^(North|South|Coast) (anc|ancestral)$", "\\1 core", x); sub("^(North|South|Coast) (der|derived)$", "\\1 frontier", x) }
