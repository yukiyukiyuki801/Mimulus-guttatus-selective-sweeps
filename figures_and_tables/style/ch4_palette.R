# Ch4 paper figure style. Source this file in every final figure script.
# Rules: one hue per clade (North blue, South red, Coast green); ancestral = dark shade + solid line + filled symbol,
# derived = light shade + dashed line + open symbol. Sweep types and methods use hues that are NOT clade hues (purple scale,
# teal/brown), so they never read as a clade. Ancestry components (fastmixture, TESS3) use the clade mid colours.
CLADE <- c(North = "#2171B5", South = "#CB4335", Coast = "#238B45")                     # clade mid colour (ancestry K = 3, clade-level plots)
GROUP <- c("North core" = "#08519C", "North frontier" = "#6BAED6",
           "South core" = "#99000D", "South frontier" = "#F4A582",
           "Coast core" = "#00441B", "Coast frontier" = "#74C476")                             # six focal groups
GROUP_ORDER <- names(GROUP)
LINETYPE <- c(anc = "solid", der = "dashed", core = "solid", frontier = "dashed")                                             # lines (demography curves, trajectories)
SHAPE_CLADE <- c(North = 21, South = 22, Coast = 24)                                     # circle / square / triangle
FILL_LINEAGE <- c(anc = "filled", der = "open", core = "filled", frontier = "open")                                          # derived symbols: white fill, coloured outline
group_shape <- function(g) unname(SHAPE_CLADE[sub(" .*", "", g)])
group_fill  <- function(g) ifelse(grepl(" frontier$", g), "white", unname(GROUP[g]))
ANCESTRY <- c(North = CLADE[["North"]], South = CLADE[["South"]], Coast = CLADE[["Coast"]]) # fastmixture / TESS3 K = 3 components
BACKGROUND_SAMPLE <- "grey80"                                                            # non-focal samples in PCA / maps
SWEEP <- c(hard = "#3F007D", soft = "#9E9AC8", ambiguous = "#BDBDBD", neutral = "#F0F0F0")  # dark purple / light purple / grey / near-white
METHOD <- c(diPloSHIC = "#01665E", HaploSweep = "#8C510A", both = "#252525")             # teal / brown / near-black
SPECIES <- c(guttatus = "#4D4D4D", nasutus = "#AA3377", laciniatus = "#EE99AA", glaucescens = "#999933",
             corallinus = "#CC6677", "S. decorus" = "#882255", "N. decorus" = "#DDCC77",
             tilingii = "#88CCEE", caespitosa = "#44AA99", minor = "#BBBBBB")             # nasutus is the highlighted introgression partner
ORIGIN <- c("pre-split standing" = "#4D4D4D", "post-split standing" = "#969696", "new mutation" = "#E6AB02")  # SLiM allele origin
SIG <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "n.s."))))
# Continuous scales: sequential = viridis "mako" (FST, IBD, densities) or "rocket" (enrichment); never rainbow.
# Fonts: Arial/Helvetica 8-12 pt at final size (PLOS Biology); full page 7.5 x 8.75 in; export TIFF 600 dpi + PDF.
theme_ch4 <- function(base = 9) ggplot2::theme_classic(base_size = base, base_family = "Helvetica") +
  ggplot2::theme(strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(face = "bold"),
                 plot.title = ggplot2::element_text(face = "bold", size = base + 2), legend.key.size = ggplot2::unit(0.35, "cm"))
# Trait-related GO categories (candidate_genes_current_rules_20261205/go_categories; Okabe-Ito colours, used only in function maps)
FUNCTION <- c("Flowering and reproduction" = "#E69F00", "Temperature response" = "#56B4E9", "Water, osmotic and ABA response" = "#009E73",
              "Phenylpropanoid, flavonoid, terpenoid and UV" = "#D55E00", "Cuticle and wax" = "#CC79A7")
# Group labels: core = former "ancestral", frontier = former "derived" group of a clade (renamed 11 Dec 2026). to_cf() translates
# old labels still stored in input tables ("North anc", "North ancestral", ...) to the display labels used here.
to_cf <- function(x) { x <- as.character(x)
  x <- sub("^(North|South|Coast) (anc|ancestral)$", "\\1 core", x); sub("^(North|South|Coast) (der|derived)$", "\\1 frontier", x) }
GROUP_OLD <- setNames(c("North anc", "North der", "South anc", "South der", "Coast anc", "Coast der"), GROUP_ORDER)  # old labels, same order (column names of input tables)
