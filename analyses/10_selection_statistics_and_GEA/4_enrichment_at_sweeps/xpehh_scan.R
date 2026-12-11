# rehh 3.2.3 scan_hh per population (5 Dec 2026). Unpolarized (polarized = FALSE: IES integrates EHHS over
# all haplotypes, Sabeti et al. 2007 / Tang et al. 2007 definition used by rehh for XP-EHH), discard_integration_at_border = TRUE,
# physical positions (no empirical recombination map), default EHH limits.
suppressMessages(library(rehh)); a <- commandArgs(TRUE); pair <- a[1]; chrom <- a[2]; W <- a[3]; th <- as.integer(a[4])
pos <- scan(file.path(W, paste0(pair, "_", chrom, "_pos.txt")), quiet = TRUE)
for (pop in c("anc", "der")) {
  m <- jsonlite::fromJSON(file.path(W, paste0(pair, "_", chrom, "_", pop, ".json")))
  x <- readBin(file.path(W, paste0(pair, "_", chrom, "_", pop, ".u8")), "raw", n = m$nhap * m$nmrk)
  hap <- matrix(as.integer(x), nrow = m$nhap, ncol = m$nmrk, byrow = TRUE)
  ids <- paste0(chrom, "_", pos); colnames(hap) <- ids
  hh <- new("haplohh", chr.name = chrom, positions = setNames(as.numeric(pos), ids), haplo = hap)
  s <- scan_hh(hh, polarized = FALSE, discard_integration_at_border = TRUE, threads = th)
  saveRDS(s, file.path(W, paste0(pair, "_", chrom, "_", pop, "_scan.rds")))
}
cat("done", pair, chrom, "\n")
