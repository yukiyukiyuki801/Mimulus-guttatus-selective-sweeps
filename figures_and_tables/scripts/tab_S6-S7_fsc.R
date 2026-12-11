# Demographic history tables (FSC parameters, FSC models, moments for diPloSHIC, SMC++ penalties). FSC two-population histories (anc vs der within each clade) used for the SLiM simulations.
# Sheet "Parameters": point estimate and conditional 95% block-bootstrap interval (100 refits) of every parameter, fsc_*/results/
#   bootstrap_conditional_intervals.tsv; Ne converted to diploid (FSC haploid copies / 2). Sheet "Models": SI/IM/AM/SC comparison,
#   fsc_*/results/model_comparison.tsv (AIC from the natural-log likelihood; delta AIC within pair).
source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
fs <- c(North = "fsc_north_reoptimization_20261109", South = "fsc_south_reoptimization_20261110", Coast = "fsc_coast_fourfold_N3_20261110")
PL <- c(NA0 = "Ancestral-group Ne, recent epoch", NA1 = "Ancestral-group Ne, middle epoch", NA2 = "Ancestral-group Ne, oldest epoch (to split)",
        ND0 = "Derived-group Ne, recent epoch", ND1 = "Derived-group Ne, middle epoch", ND2 = "Derived-group Ne, oldest epoch (to split)",
        NROOT = "Root (pre-split) Ne", TA1 = "Ancestral group: end of recent epoch", TA2 = "Ancestral group: end of middle epoch",
        TD1 = "Derived group: end of recent epoch", TD2 = "Derived group: end of middle epoch", TSPLIT = "Split time",
        TMCHANGE = "Change between recent and older migration rates", TFLOW = "Start of gene flow (secondary contact)",
        MA_YOUNG = "Migration into ancestral group, recent", MA_OLD = "Migration into ancestral group, older",
        MD_YOUNG = "Migration into derived group, recent", MD_OLD = "Migration into derived group, older")
fmt <- function(v, p) ifelse(grepl("^(MA|MD)", p), formatC(v, format = "e", digits = 2), formatC(round(v), format = "d", big.mark = ","))
par <- do.call(rbind, lapply(names(fs), function(p) { x <- read.delim(file.path(F, fs[[p]], "results/bootstrap_conditional_intervals.tsv"))
  mc <- read.delim(file.path(F, fs[[p]], "results/model_comparison.tsv")); best <- mc$config[mc$delta_AIC == 0]
  isN <- grepl("^N", x$parameter); dv <- ifelse(isN, 2, 1)
  data.frame(Clade = p, Model = best, Parameter = x$parameter, Description = PL[x$parameter],
             Units = ifelse(isN, "diploid individuals", ifelse(grepl("^T", x$parameter), "generations ago", "per generation (forward)")),
             "Point estimate" = fmt(x$point_estimate / dv, x$parameter), "Bootstrap median" = fmt(x$median / dv, x$parameter),
             "95% CI lower" = fmt(x$lower / dv, x$parameter), "95% CI upper" = fmt(x$upper / dv, x$parameter), check.names = FALSE) }))
stopifnot(!anyNA(par$Description))
mod <- do.call(rbind, lapply(names(fs), function(p) { m <- read.delim(file.path(F, fs[[p]], "results/model_comparison.tsv"))
  data.frame(Clade = p, Model = m$model, "Ne epochs per group" = m$Ne_epochs, Parameters = m$k, "log10 likelihood" = round(m$log10_likelihood, 1),
             "Monte Carlo SD (log10)" = round(m$MC_SD_log10, 2), AIC = round(m$AIC, 1), "Delta AIC" = round(m$delta_AIC, 1),
             "Held-out log10 likelihood" = round(m$heldout_log10_likelihood, 1), "Split (generations)" = formatC(m$split_generations, format = "d", big.mark = ","),
             "Independent starts near optimum" = m$near_optimum_independent_starts, Selected = ifelse(m$delta_AIC == 0, "yes", ""), check.names = FALSE) }))
notes_fsc <- c("SI: isolation; IM: isolation with continuous migration; AM: ancient migration then isolation; SC: secondary contact. Each group has three Ne epochs.",
  "Fit to the joint folded 20 x 20 site frequency spectrum of fourfold-degenerate sites (204-205 fitting and 52 held-out 1-Mb blocks per pair); mutation rate 1.5e-8 per site per generation, 1 generation = 1 year.",
  "Ne is diploid (FSC haploid copies / 2). Migration: forward proportion of the receiving group made of migrants per generation.")
write_tab(par, "T_fsc_parameters", "<NUM> Table. FSC two-population histories (ancestral vs derived group within each clade) used for the SLiM simulations: parameters of the selected model.",
  c(notes_fsc, "95% CI: conditional interval from 100 refits to 1-Mb block-bootstrap spectra. Coast root Ne was held at its point value in the refits.", "Distributions of all parameters: S7 Fig B."))
write_tab(mod, "T_fsc_models", "<NUM> Table. FSC model comparison (SI, IM, AM, SC) per clade.",
  c(notes_fsc, "AIC from the natural-log likelihood; delta AIC within clade. Independent starts near optimum: optimizations from different starting points reaching the best likelihood."))

# ---- S5C: one-population moments histories used to simulate diPloSHIC training data ----
mo <- read.delim(file.path(F, "selection_scans/diploshic_single_cnn_s001_20261101/figures/diploshic_training_demographies_six_groups.tsv"))
mo$Group <- GL[mo$group]; stopifnot(!anyNA(mo$Group))
mc <- data.frame(Group = mo$Group, Epoch = mo$epoch, "Start (generations ago)" = round(mo$start_generations_ago), "Diploid Ne" = round(mo$diploid_Ne), check.names = FALSE)
mc <- mc[order(match(mc$Group, GL), -mc$Epoch), ]
write_tab(mc, "T_moments_diploshic", "<NUM> Table. One-population moments histories used to simulate diPloSHIC training data (discoal).",
  c("Each epoch runs from its start time (generations ago) towards the present until the next epoch starts. Fit to each group's folded site frequency spectrum of 550-kb genomic background regions; mutation rate 1.5e-8, 1 generation = 1 year.",
    "Shown as S6 Fig C."))

# ---- S5D: SMC++ selected regularization penalty per dataset ----
SM <- file.path(F, "smcpp_runs/smcpp_hierarchical_subsampled_20261117/results")
ds <- c(north_anc = "North ancestral", north_der = "North derived", south_anc = "South ancestral", south_der = "South derived", coast_anc = "Coast ancestral",
        coast_der = "Coast derived", north_clade = "North clade", south_clade = "South clade", coast_clade = "Coast clade")
sd <- do.call(rbind, lapply(names(ds), function(d) { j <- jsonlite::fromJSON(file.path(SM, "selected", paste0(d, ".json")))
  data.frame(Dataset = ds[[d]], "Selected penalty" = j$regularization, check.names = FALSE) }))
write_tab(sd, "T_smcpp_penalty", "<NUM> Table. SMC++ regularization penalty selected per dataset.",
  c("Penalties 4, 5 and 6 were fitted on 11 chromosomes; the selected penalty has the highest likelihood on the 3 held-out chromosomes (Chr_03, 08, 13), then refitted on all 14.",
    "Clades use 30 representative individuals each; 10 knots, mutation rate 1.5e-8, 1 generation = 1 year. Curves under all three penalties: S6 Fig B."))
