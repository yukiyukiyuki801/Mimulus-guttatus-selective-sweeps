# Combine per-chromosome scans and compute standardized XP-EHH (rehh ies2xpehh: log(IES_der / IES_anc), standardized genome-wide;
# positive = longer haplotypes in the derived group = candidate selection in derived; negative = in ancestral).
suppressMessages(library(rehh)); W <- commandArgs(TRUE)[1]; O <- commandArgs(TRUE)[2]
for (pair in c("north", "south", "coast")) {
  ch <- sprintf("Chr_%02d", 1:14)
  der <- do.call(rbind, lapply(ch, function(c) readRDS(file.path(W, paste0(pair, "_", c, "_der_scan.rds")))))
  anc <- do.call(rbind, lapply(ch, function(c) readRDS(file.path(W, paste0(pair, "_", c, "_anc_scan.rds")))))
  x <- ies2xpehh(der, anc, popname1 = paste0(pair, "_der"), popname2 = paste0(pair, "_anc"), include_freq = TRUE)
  i <- grep("^XPEHH_", names(x)); names(x)[i] <- "XPEHH"; names(x)[i + 1] <- "LOGPVALUE"; x <- x[, c("CHR", "POSITION", "XPEHH", "LOGPVALUE")]
  write.table(x, gzfile(file.path(O, paste0("xpehh_", pair, ".tsv.gz"))), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(pair, nrow(x), sum(!is.na(x$XPEHH)), "\n")
}
