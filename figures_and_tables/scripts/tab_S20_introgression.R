# nasutus introgression windows that overlap South sweep windows (Fig 7C-E, S21 Fig) and the
# genome-wide Dsuite f-branch values of Fig 7A.
# Sources (read-only), selection_scans/species_level_introgression_20261113/:
#   results/selected_window_fdM_fixed50kb.tsv.gz (trio P1 = guttatus Coast, P2 = guttatus South, P3 = nasutus; fixed 50-kb windows),
#   results/s25_overlap_windows.tsv (tier I2 x S2 = top 5% fdM x P(hard)+P(soft) >= 0.9 any type, SNP filter on; Fig 7C),
#   results/s32_overlap_null_interval.tsv, results/s26_overlap_cores.tsv (nasutus-like core allele frequencies),
#   results/s30_overlap_genes_with_symbols.tsv, results/rndmin_candidates_and_background.tsv (RNDmin, if listed),
#   dsuite/out/main/fbranch_p0.01.txt (values and Z-scores) and fbranch_p0.000227.txt (Bonferroni);
#   selection_scans/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv (sweep calls).
# Writes tabs T_introgression_windows, T_dsuite and data file tables/data/D_introgression_windows (all top-5% fdM windows).
source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
# write_data: shared helper in table_helpers.R (numbered file names, 8 Dec 2026)
I <- file.path(F, "selection_scans/species_level_introgression_20261113"); IR <- file.path(I, "results")
w <- read.delim(gzfile(file.path(IR, "selected_window_fdM_fixed50kb.tsv.gz")))
w <- w[w$P1 == "gutC" & w$P2 == "gutS" & w$P3 == "nasutus" & w$tested %in% c(TRUE, "True"), ]
w$I1 <- w$candidate %in% c(TRUE, "True"); w$I2 <- w$f_dM >= quantile(w$f_dM, 0.95)
h <- read.delim(file.path(F, "selection_scans/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv"))
h <- h[h$group %in% c("south_anc_node1145_noSCH", "south_der_node1194") & h$keep_primary %in% c(TRUE, "True"), ]
h$P <- h$prob_hard + h$prob_soft; h$type <- ifelse(h$prob_hard >= 3 * h$prob_soft, "hard", ifelse(h$prob_soft >= 3 * h$prob_hard, "soft", "ambiguous"))
sw <- function(g) { x <- h[h$group == g, ]; m <- match(paste(w$chrom, w$start0), paste(x$chrom, x$start0)); list(P = x$P[m], type = x$type[m]) }
sa <- sw("south_anc_node1145_noSCH"); sd <- sw("south_der_node1194")
lab <- function(s) ifelse(is.na(s$P), "not eligible", ifelse(s$P >= 0.9, s$type, sprintf("not a sweep (%.2f)", s$P)))
o <- read.delim(file.path(IR, "s25_overlap_windows.tsv")); o <- o[o$introgression_tier == "I2" & o$sweep_tier == "S2", ]
nl <- read.delim(file.path(IR, "s32_overlap_null_interval.tsv"))
stopifnot(all(nl$overlap == as.vector(table(o$group)[nl$group])))
gn <- read.delim(file.path(IR, "s30_overlap_genes_with_symbols.tsv"), na.strings = c("", "NA"))
cr <- read.delim(file.path(IR, "s26_overlap_cores.tsv"))
win <- sprintf("%s:%.2f", w$chrom, w$start0 / 1e6)
genes <- tapply(seq_len(nrow(gn)), gn$window, function(i) paste(ifelse(is.na(gn$Arabidopsis_symbol[i]) | gn$Arabidopsis_symbol[i] == gn$Arabidopsis_id[i],
  gn$gene_id[i], sprintf("%s (%s-like)", gn$gene_id[i], gn$Arabidopsis_symbol[i])), collapse = "; "))
mk <- function(x, idx) data.frame(Chromosome = x$chrom, `Window start (bp)` = x$start0, `Window end (bp)` = x$end0,
  fdM = round(x$f_dM, 3), D = round(x$D, 3), `dxy South-nasutus` = signif(x$dxy_P2P3, 3), `dxy Coast-nasutus` = signif(x$dxy_P1P3, 3),
  `Informative sites` = x$n_usable, `Top 1% + BH candidate` = ifelse(x$I1, "yes", ""),
  `South core sweep` = lab(sa)[idx], `South core P(hard)+P(soft)` = round(sa$P[idx], 3), `South frontier sweep` = lab(sd)[idx], `South frontier P(hard)+P(soft)` = round(sd$P[idx], 3), check.names = FALSE)

# ---- T_introgression_windows: top-5% fdM windows overlapping a South sweep window (Fig 7C) ----
ov <- which(w$I2 & ((!is.na(sa$P) & sa$P >= 0.9) | (!is.na(sd$P) & sd$P >= 0.9)))
T1 <- data.frame(Window = win[ov], mk(w[ov, ], ov), check.names = FALSE)
m26 <- match(paste(w$chrom[ov], w$start0[ov]), paste(cr$chrom, cr$start0))
T1$`Core SNP (bp)` <- cr$core_pos1[m26]; T1$`nasutus-like allele: nasutus` <- round(cr$f_nasutus[m26], 2)
T1$`South core` <- round(cr$f_South_anc[m26], 2); T1$`South frontier` <- round(cr$f_South_der[m26], 2); T1$`Coast` <- round(cr$f_coast[m26], 2)
T1$Genes <- unname(genes[T1$Window])
chk <- unique(paste(o$chrom, o$start0)); stopifnot(setequal(chk, paste(w$chrom[ov], w$start0[ov])),
  sum(T1$`South frontier sweep` %in% c("hard", "soft", "ambiguous")) == nl$overlap[nl$group == "south_der_node1194"],
  sum(T1$`South core sweep` %in% c("hard", "soft", "ambiguous")) == nl$overlap[nl$group == "south_anc_node1145_noSCH"], all(!is.na(m26)))
T1 <- T1[order(T1$Chromosome, T1$`Window start (bp)`), ]
nt <- sprintf("%s: %d windows overlap vs %.1f expected (circular-shift 95%% interval %g-%g, p = %.2f).", c(south_anc_node1145_noSCH = "South core", south_der_node1194 = "South frontier")[nl$group],
  nl$overlap, nl$null_mean, nl$null_lo95, nl$null_hi95, nl$p)
write_tab(T1, "T_introgression_windows", "<NUM> Table. nasutus introgression windows that overlap South sweep windows.",
  c("Introgression: fixed 50-kb windows, Dsuite trio P1 = guttatus Coast, P2 = guttatus South, P3 = M. nasutus (outgroup Porch). Windows with fdM in the top 5% (152 windows) of the 3,031 windows with >= 100 informative sites (of 4,876 grid windows); 'Top 1% + BH candidate' = also in the stricter candidate set (top 1% fdM and permutation BH q < 0.05).",
    "fdM, D: per-window statistics of that trio (positive = excess sharing between South and nasutus). dxy: mean pairwise divergence per site.",
    "Sweep: South core / frontier diPloSHIC call of the same 50-kb target (>= 200 segregating SNPs, >= 30% callable): hard / soft / ambiguous (3-fold rule) if P(hard)+P(soft) >= 0.9, otherwise 'not a sweep' with the score; 'not eligible' = target removed by the SNP filter.",
    nt,
    "nasutus-like allele: frequency of the nasutus-enriched allele at the window's core SNP (original calls) in nasutus, South core, South frontier and Coast guttatus.",
    "Genes: annotated genes in the window; '-like' symbols are Arabidopsis best hits (putative).",
    "All top-5% fdM windows: introgression data file."))

# ---- D_introgression_windows: all top-5% fdM windows ----
i2 <- which(w$I2); D <- data.frame(Window = win[i2], mk(w[i2, ], i2), check.names = FALSE)
D <- D[order(-D$fdM), ]
write_data(D, "D_introgression_windows", "<NUM> Data. nasutus to South guttatus introgression windows (top 5% fdM).",
  c("Fixed 50-kb windows, Dsuite trio P1 = guttatus Coast, P2 = guttatus South, P3 = M. nasutus, outgroup Porch; top 5% of fdM among tested windows; sorted by fdM.",
    "Top 1% + BH candidate: also in the strict candidate set. Sweep columns: South core / frontier diPloSHIC calls of the same target (current rules), as in the introgression x sweep table."))

# ---- D_dsuite: genome-wide f-branch, all values >= 0.02 (Fig 7A prints >= 0.1); data file, not a table (8 Dec 2026) ----
rd <- function(f, skip = 0) { x <- read.delim(file.path(I, "dsuite/out/main", f), nrows = 22, skip = skip, check.names = FALSE); x$Outgroup <- NULL; x }
L <- readLines(file.path(I, "dsuite/out/main/fbranch_p0.01.txt")); zs <- grep("^# Z-scores", L)
fb <- rd("fbranch_p0.01.txt"); z <- rd("fbranch_p0.01.txt", skip = zs); fbb <- rd("fbranch_p0.000227.txt")
stopifnot(identical(fb$branch, z$branch), identical(fb$branch, fbb$branch))
NAME <- c(gutN = "guttatus North", gutC = "guttatus Coast", gutS = "guttatus South", nasutus = "M. nasutus", laciniatus = "M. laciniatus", glaucescens = "M. glaucescens",
          corallinus = "M. corallinus", southern_decorus = "M. decorus (S)", northern_decorus = "M. decorus (N)", tilingii = "M. tilingii", caespitosa = "M. caespitosa", minor = "M. minor")
nmd <- function(d) paste(NAME[strsplit(d, ",")[[1]]], collapse = ", ")
tx <- setdiff(names(fb), c("branch", "branch_descendants"))
lg <- do.call(rbind, lapply(tx, function(p3) data.frame(branch = fb$branch, desc = fb$branch_descendants, p3 = p3,
  fb = suppressWarnings(as.numeric(fb[[p3]])), z = suppressWarnings(as.numeric(z[[p3]])), fbb = suppressWarnings(as.numeric(fbb[[p3]])))))
lg <- lg[!is.na(lg$fb) & lg$fb >= 0.02, ]
T2 <- data.frame(`Branch (b = Dsuite id)` = lg$branch, `Branch taxa` = sapply(lg$desc, nmd), `Partner taxon` = NAME[lg$p3],
  `f-branch` = round(lg$fb, 3), `Z-score` = round(lg$z, 1), `Bonferroni significant` = ifelse(!is.na(lg$fbb) & lg$fbb > 0, "yes", ""), check.names = FALSE)
T2 <- T2[order(-T2$`f-branch`), ]
stopifnot(nrow(T2) <= 60, all(T2$`Z-score` >= 2.5, na.rm = TRUE))
write_data(T2, "D_dsuite", "<NUM> Data. Genome-wide excess allele sharing between guttatus clades and other Mimulus taxa (Dsuite f-branch).",
  c("Native Dsuite Dtrios / Fbranch on the merged all-sites data (42.6 million callable sites), taxon tree ((tilingii,(caespitosa,minor)),((decorus N, decorus S),(corallinus,((guttatus North, glaucescens),((guttatus Coast, guttatus South),(nasutus, laciniatus)))))), outgroup Porch.",
    "f-branch: excess allele sharing between the branch (a tip or the ancestor of the listed taxa) and the partner taxon, from trios with p < 0.01; values >= 0.02 shown (Fig 7A prints values >= 0.1).",
    "Z-score: block-jackknife Z of the f-branch value. Bonferroni significant: f-branch also > 0 at p < 0.05/220.",
    "Deep branches (ancestors of several taxa) indicate old sharing and cannot identify a recent donor."))
cat(dim(T1), dim(T2), dim(D), "\n")
