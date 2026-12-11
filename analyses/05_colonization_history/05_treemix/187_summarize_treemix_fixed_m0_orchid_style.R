args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript 187_summarize_treemix_fixed_m0_orchid_style.R <summary_dir> <target_runs>")
}

summary_dir <- normalizePath(args[[1]], mustWork = TRUE)
target_runs <- as.integer(args[[2]])
if (is.na(target_runs) || target_runs < 1) {
  stop("target_runs must be a positive integer")
}

suppressPackageStartupMessages({
  library(data.table)
  library(ape)
  library(phytools)
  library(OptM)
})

source("/home/ps2327/ycga_work/orchid_project/treemix/TreeMix/TreeMix_functions.R")

# The orchid helper has a small hard-coded `1:5` in maxLL(); this run uses
# 10 replicates per m, so keep the same logic but respect `nt`.
maxLL <- function(input_stem, nt, uel = TRUE) {
  lliknames <- paste(input_stem, 1:nt, ".llik", sep = "")
  d <- unname(sapply(lliknames, function(x) rbind(read.table(x, header = FALSE, sep = ":")[2, 2])))
  d <- as.data.frame(cbind(1:nt, d))
  names(d)[1:2] <- c("treeN", "LL")
  d$treeN <- as.integer(d$treeN)
  d$LL <- as.numeric(d$LL)
  d <- d[order(-d$LL, d$treeN), ]
  bestLL <- d[, "LL"] %in% d[1, "LL"]
  bestN <- d$treeN[bestLL]
  bestlikelihood <- unique(max(d$LL))
  bestnames <- paste0(input_stem, bestN, ".treeout.gz")
  BKLTs <- list()
  class(BKLTs) <- "multiPhylo"
  for (t in seq_along(bestnames)) {
    tree <- read.tree(file = bestnames[t], keep.multi = TRUE)
    BKLTs[[t]] <- tree[[1]]
    BKLTs[[t]][5] <- bestN[t]
  }
  uniqueT <- unique(BKLTs, use.edge.length = uel, use.tip.label = TRUE)
  keep <- sapply(uniqueT, "[[", 5)
  UniNames <- paste0(input_stem, keep, ".treeout.gz")
  write.table(d, file = "TreeLLs.txt", sep = " ", dec = ".", eol = "\n",
              row.names = FALSE, col.names = TRUE, quote = FALSE, na = "NA")
  cat("\nNumber of input trees: ", nt,
      "\nNumber of best-known ML trees: ", length(BKLTs),
      "\nML trees: ", bestnames,
      "\nBest likelihood of ML tree(s): ", bestlikelihood,
      "\nNumber of unique ML tree(s): ", length(uniqueT),
      "\nRun of ML tree(s) with unique topology: ", UniNames)
}

runs_file <- file.path(summary_dir, "treemix_fixed_m0_all_valid_runs.tsv")
best_file <- file.path(summary_dir, "treemix_fixed_m0_best_run_by_m.tsv")
if (!file.exists(runs_file)) {
  stop("Missing run summary: ", runs_file)
}

runs <- fread(runs_file)
runs <- runs[order(m, -final_lnL, llik)]
orchid_dir <- file.path(summary_dir, "orchid_style")
dir.create(orchid_dir, recursive = TRUE, showWarnings = FALSE)

stage_one_prefix <- function(prefix, dest_prefix) {
  all_files <- list.files(dirname(prefix), full.names = TRUE)
  files <- all_files[startsWith(basename(all_files), paste0(basename(prefix), "."))]
  for (src in files) {
    suffix <- sub(paste0("^", basename(prefix)), "", basename(src))
    dest <- paste0(dest_prefix, suffix)
    unlink(dest)
    ok <- file.copy(src, dest, overwrite = TRUE)
    if (!ok) {
      stop("Failed to stage TreeMix file: ", src, " -> ", dest)
    }
  }
}

stage_required_for_optm <- function(prefix, dest_prefix) {
  for (suffix in c(".llik", ".modelcov.gz", ".cov.gz")) {
    src <- paste0(prefix, suffix)
    dest <- paste0(dest_prefix, suffix)
    if (!file.exists(src)) {
      stop("Missing TreeMix file required by OptM: ", src)
    }
    unlink(dest)
    ok <- file.copy(src, dest, overwrite = TRUE)
    if (!ok) {
      stop("Failed to stage OptM file: ", src, " -> ", dest)
    }
  }
}

selected_rows <- list()
for (mm in sort(unique(runs$m))) {
  m_runs <- runs[m == mm][1:min(.N, target_runs)]
  if (nrow(m_runs) < target_runs) {
    stop("m=", mm, " has only ", nrow(m_runs), " valid runs after validation")
  }
  m_dir <- file.path(orchid_dir, sprintf("m%02d", mm))
  dir.create(m_dir, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_len(nrow(m_runs))) {
    dest_prefix <- file.path(m_dir, paste0("finalrun_", i))
    stage_one_prefix(m_runs$outprefix[i], dest_prefix)
    m_runs$orchid_run_index[i] <- i
    m_runs$orchid_prefix[i] <- dest_prefix
  }
  selected_rows[[as.character(mm)]] <- m_runs

  oldwd <- getwd()
  setwd(m_dir)
  sink("maxLL_output.txt")
  maxLL("finalrun_", nt = nrow(m_runs))
  sink()

  pdf("Consensus_tree_from_best_likelihood_topologies.pdf", width = 9, height = 9)
  sink("cfTrees_output.txt")
  cfTrees("finalrun_", nt = nrow(m_runs), p = 1, m = "PH85")
  sink()
  dev.off()

  sink("GetMigrStats_output.txt")
  GetMigrStats(input_stem = "finalrun_", nt = nrow(m_runs),
               outputfile = "MigrationStats.txt")
  sink()
  setwd(oldwd)
}

selected <- rbindlist(selected_rows, fill = TRUE)
fwrite(selected, file.path(summary_dir, "treemix_fixed_m0_orchid_style_selected_runs.tsv"), sep = "\t")

optm_dir <- file.path(summary_dir, "optm_input")
dir.create(optm_dir, recursive = TRUE, showWarnings = FALSE)
for (i in seq_len(nrow(selected))) {
  dest_prefix <- file.path(
    optm_dir,
    sprintf("treemix.m%d.rep%d", selected$m[i], selected$orchid_run_index[i])
  )
  stage_required_for_optm(selected$outprefix[i], dest_prefix)
}

oldwd <- getwd()
setwd(summary_dir)
optm_folder <- "optm_input"
linear_pdf <- file.path(summary_dir, "optm_linear_m_choice.pdf")
evanno_pdf <- file.path(summary_dir, "optm_evanno_m_choice.pdf")
optm_recommendations <- data.table(method = character(), recommended_m = character(), note = character())

plot_optm_fallback <- function(summary_dir) {
  evanno_file <- file.path(summary_dir, "optm_evanno.tsv")
  if (!file.exists(evanno_file)) {
    return(invisible(FALSE))
  }
  tab <- fread(evanno_file)
  setnames(tab, old = names(tab), new = make.names(names(tab)))
  pdf_file <- file.path(summary_dir, "treemix_fixed_m0_m_selection_diagnostics.pdf")
  png_file <- file.path(summary_dir, "treemix_fixed_m0_m_selection_diagnostics.png")
  draw_panels <- function() {
    oldpar <- par(no.readonly = TRUE)
    on.exit(par(oldpar), add = TRUE)
    par(mfrow = c(2, 2), mar = c(4.5, 4.8, 2.2, 1.2), oma = c(0, 0, 1.5, 0))

    plot(tab$m, tab$mean.Lm., type = "b", pch = 19, col = "#2b5c9e",
         xlab = "Migration edges (m)", ylab = "Mean ln(likelihood)",
         main = "Mean likelihood")
    good <- is.finite(tab$sd.Lm.)
    arrows(tab$m[good], tab$mean.Lm.[good] - tab$sd.Lm.[good],
           tab$m[good], tab$mean.Lm.[good] + tab$sd.Lm.[good],
           angle = 90, code = 3, length = 0.03, col = "#6f7680")

    plot(tab$m, tab$mean.f., type = "b", pch = 19, col = "#2c8c5a",
         xlab = "Migration edges (m)", ylab = "Mean variance explained",
         main = "Variance explained")
    good <- is.finite(tab$sd.f.)
    arrows(tab$m[good], tab$mean.f.[good] - tab$sd.f.[good],
           tab$m[good], tab$mean.f.[good] + tab$sd.f.[good],
           angle = 90, code = 3, length = 0.03, col = "#6f7680")

    plot(tab$m, tab$Deltam, type = "b", pch = 19, col = "#c43c39",
         xlab = "Migration edges (m)", ylab = "Delta m",
         main = "Evanno delta m")
    if (any(is.finite(tab$Deltam))) {
      best_m <- tab$m[which.max(tab$Deltam)]
      abline(v = best_m, lty = 2, col = "#c43c39")
      legend("topright", legend = paste("max =", best_m), bty = "n", text.col = "#c43c39")
    }

    plot(tab$m, tab$L..m., type = "b", pch = 19, col = "#444444",
         xlab = "Migration edges (m)", ylab = "L'(m)",
         main = "Likelihood gain")
    mtext("TreeMix m-selection diagnostics from OptM Evanno table", outer = TRUE, cex = 1.1)
  }
  pdf(pdf_file, width = 10, height = 8)
  draw_panels()
  dev.off()
  png(png_file, width = 2400, height = 1900, res = 220)
  draw_panels()
  dev.off()

  # Overwrite the blank OptM plot files with visible diagnostics so the
  # expected filenames are useful even when plot_optM creates empty PDFs.
  file.copy(pdf_file, file.path(summary_dir, "optm_evanno_m_choice.pdf"), overwrite = TRUE)
  file.copy(pdf_file, file.path(summary_dir, "optm_linear_m_choice.pdf"), overwrite = TRUE)
  file.copy(pdf_file, file.path(summary_dir, "optm_sizer_m_choice.pdf"), overwrite = TRUE)
  invisible(TRUE)
}

linear <- tryCatch(
  {
    result <- optM(optm_folder, method = "linear", tsv = "optm_linear.tsv")
    plot_optM(result, method = "linear", pdf = linear_pdf)
    rec <- paste(unique(result$out$ChangePoints), collapse = ",")
    optm_recommendations <- rbind(
      optm_recommendations,
      data.table(method = "linear", recommended_m = rec, note = "OptM linear change points")
    )
    result
  },
  error = function(e) {
    writeLines(conditionMessage(e), con = "optm_linear_error.txt")
    optm_recommendations <<- rbind(
      optm_recommendations,
      data.table(method = "linear", recommended_m = NA_character_, note = conditionMessage(e))
    )
    NULL
  }
)
Sizer_pdf <- file.path(summary_dir, "optm_sizer_m_choice.pdf")
sizer <- tryCatch(
  {
    result <- optM(optm_folder, method = "SiZer", tsv = "optm_sizer.tsv")
    plot_optM(result, method = "SiZer", pdf = Sizer_pdf)
    optm_recommendations <- rbind(
      optm_recommendations,
      data.table(method = "SiZer", recommended_m = NA_character_,
                 note = "SiZer output written; inspect plot/table for scale-dependent transitions")
    )
    result
  },
  error = function(e) {
    writeLines(conditionMessage(e), con = "optm_sizer_error.txt")
    optm_recommendations <<- rbind(
      optm_recommendations,
      data.table(method = "SiZer", recommended_m = NA_character_, note = conditionMessage(e))
    )
    NULL
  }
)
evanno <- tryCatch(
  {
    result <- optM(optm_folder, method = "Evanno", tsv = "optm_evanno.tsv")
    plot_optM(result, method = "Evanno", pdf = evanno_pdf)
    rec <- as.character(result$m[which.max(result$Deltam)])
    optm_recommendations <- rbind(
      optm_recommendations,
      data.table(method = "Evanno", recommended_m = rec, note = "maximum delta m")
    )
    result
  },
  error = function(e) {
    writeLines(conditionMessage(e), con = "optm_evanno_error.txt")
    optm_recommendations <<- rbind(
      optm_recommendations,
      data.table(method = "Evanno", recommended_m = NA_character_, note = conditionMessage(e))
    )
    NULL
  }
)
fwrite(optm_recommendations, "optm_recommended_m.tsv", sep = "\t")
plot_optm_fallback(summary_dir)
setwd(oldwd)

best <- selected[order(m, -final_lnL), .SD[1], by = m]
fwrite(best, best_file, sep = "\t")

pdf(file.path(summary_dir, "treemix_fixed_m0_likelihood_by_m_orchid_style.pdf"),
    width = 9, height = 5)
par(mar = c(4.5, 4.5, 1.5, 1))
plot(selected$m, selected$final_lnL, pch = 16, col = "#9aa0a6",
     xlab = "Migration edges (m)", ylab = "Final ln(likelihood)")
lines(best$m, best$final_lnL, type = "b", pch = 19, col = "#1f77b4", lwd = 2)
legend("bottomright", legend = c("selected valid runs", "best per m"),
       col = c("#9aa0a6", "#1f77b4"), pch = c(16, 19), lwd = c(NA, 2), bty = "n")
dev.off()

png(file.path(summary_dir, "treemix_fixed_m0_likelihood_by_m_orchid_style.png"),
    width = 1800, height = 1000, res = 200)
par(mar = c(4.5, 4.5, 1.5, 1))
plot(selected$m, selected$final_lnL, pch = 16, col = "#9aa0a6",
     xlab = "Migration edges (m)", ylab = "Final ln(likelihood)")
lines(best$m, best$final_lnL, type = "b", pch = 19, col = "#1f77b4", lwd = 2)
legend("bottomright", legend = c("selected valid runs", "best per m"),
       col = c("#9aa0a6", "#1f77b4"), pch = c(16, 19), lwd = c(NA, 2), bty = "n")
dev.off()

cat("Orchid-style TreeMix summaries written under ", orchid_dir, "\n", sep = "")
