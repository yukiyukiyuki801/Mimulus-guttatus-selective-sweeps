# Shared plotting settings (4 Dec 2026)
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg); library(ggrepel)})
setwd("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/morphology_six_groups_20261204")
P <- readRDS("results/prepared.rds")
grp_cols <- c("North anc" = "#08519C", "North der" = "#6BAED6", "South anc" = "#B2182B",
              "South der" = "#F4A261", "Coast anc" = "#1B7837", "Coast der" = "#7FBF7B")
grp_shapes <- c("North anc" = 21, "North der" = 1, "South anc" = 22, "South der" = 0, "Coast anc" = 24, "Coast der" = 2)
grp_fill <- c("North anc" = "#08519C", "North der" = NA, "South anc" = "#B2182B", "South der" = NA, "Coast anc" = "#1B7837", "Coast der" = NA)
grp_lty <- c("North anc" = "solid", "North der" = "dashed", "South anc" = "solid", "South der" = "dashed", "Coast anc" = "solid", "Coast der" = "dashed")
trait_lab <- c(Flowering = "Flowering time", germ_time = "Germination time", Node = "Node of first flower",
               Stolons = "Stolons", Internode12 = "Internode 1-2", Internode23 = "Internode 2-3", StemThick = "Stem thickness",
               FloralPC1 = "Floral size PC1", TotalFlowerLength = "Total flower length", CorollaWidth = "Corolla width",
               CorollaTubeLength = "Corolla tube length", StamenLength = "Stamen length", PistilLength = "Pistil length",
               PistilStamen = "Pistil - stamen", proportion.absorbing = "UV-absorbing proportion", gs = "gs (baseline)",
               sla = "SLA", d13C = "d13C", d15N = "d15N", CN = "C:N", stomata_density = "Stomatal density",
               Stomata_length = "Stomatal length", trichomes = "Trichomes", Lobing = "Leaf lobing", tlp = "Turgor loss point",
               Wilt = "Wilt", Gs_wilt = "gs at wilt")
theme_set(theme_classic(base_size = 11) + theme(legend.text = element_text(size = 10), axis.text = element_text(size = 9.5, colour = "black")))
save_fig <- function(p, name, w, h) {
  ggsave(file.path("figures", paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path("figures", paste0(name, ".png")), p, width = w, height = h, dpi = 300, device = agg_png)
}
