#!/usr/bin/env Rscript
# Render the frozen dating result; no inference, branch lengths or priors change.
suppressPackageStartupMessages({library(ape); library(ggplot2); library(jsonlite)})
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else "phylogeny_dating/iqtree_genes_calibrated_20261107")
out <- file.path(root, "figures")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
tab <- read.delim(file.path(root, "results/all_node_ages.tsv"), check.names = FALSE)
meta <- read.delim(file.path(root, "inputs/samples135.tsv"), check.names = FALSE)
named <- read.delim(file.path(root, "results/named_node_ages.tsv"), check.names = FALSE)
tree <- read.tree(file.path(root, "results/ingroup134_posterior_median_Ma.nwk"))
nt <- length(tree$tip.label)
stopifnot(nt == 134L, tree$Nnode == nrow(tab), length(unique(tab$parameter)) == nrow(tab))
descendants <- function(n) {
  if (n <= nt) return(tree$tip.label[n])
  unlist(lapply(tree$edge[tree$edge[, 1] == n, 2], descendants), use.names = FALSE)
}
key <- function(x) paste(sort(x), collapse = ",")
keys <- vapply(strsplit(tab$members, ",", fixed = TRUE), key, character(1))
nodes <- data.frame(node = seq_len(nt + tree$Nnode), age = 0, low = 0, high = 0,
                    parameter = "", group = "Other species", count = 1L,
                    label = "", stringsAsFactors = FALSE)
for (n in nodes$node) {
  d <- descendants(n)
  mm <- meta[match(d, meta$sequence_id), ]
  stopifnot(!anyNA(mm$sequence_id))
  groups <- unique(ifelse(mm$species_label == "guttatus", mm$broad_clade, "Other species"))
  nodes$group[n] <- if (length(groups) == 1) groups else "Backbone"
  nodes$count[n] <- length(d)
  if (n > nt) {
    row <- tab[match(key(d), keys), ]
    stopifnot(nrow(row) == 1, !is.na(row$parameter))
    nodes[n, c("age", "low", "high", "parameter")] <-
      row[, c("posterior_median_Ma", "equal_tail_025_Ma", "equal_tail_975_Ma", "parameter")]
  } else {
    sample <- sub("_S[0-9]+_.*$", "", mm$sample_id)
    sample <- sub("_.*$", "", sample)
    nodes$label[n] <- paste0(sample, " | ", mm$population_group, " | ", mm$sequence_id)
  }
}
node_for <- function(ids) {
  found <- which(vapply(nodes$node, function(n) key(descendants(n)) == key(ids), logical(1)))
  stopifnot(length(found) == 1L)
  found
}
major <- data.frame(group = c("southern", "coastal", "northern", "MINOR", "CAESPITOSA", "TILI"),
  label = c("Southern guttatus", "Coastal guttatus", "Northern guttatus", "M. minor", "M. caespitosa", "M. tilingii"))
major$node <- vapply(major$group, function(g) {
  ids <- if (g %in% c("southern", "coastal", "northern"))
    meta$sequence_id[meta$broad_clade == g] else meta$sequence_id[meta$species_label == g]
  node_for(ids)
}, integer(1))
guttatus_groups <- unique(meta$population_group[meta$species_label == "guttatus"])
stopifnot(length(guttatus_groups) == 22L)
clade_groups <- data.frame(group = c(guttatus_groups, "MINOR", "CAESPITOSA", "TILINGII"),
                          stringsAsFactors = FALSE)
clade_groups$label <- clade_groups$group
clade_groups$label[match(c("MINOR", "CAESPITOSA", "TILINGII"), clade_groups$group)] <-
  c("M. minor", "M. caespitosa", "M. tilingii")
clade_groups$node <- vapply(clade_groups$group, function(g)
  node_for(meta$sequence_id[meta$population_group == g]), integer(1))
stopifnot(length(unique(clade_groups$node)) == 25L,
          sum(nodes$count[clade_groups$node]) == 134L)
colours <- c(northern = "#3971A5", coastal = "#329589", southern = "#C88A35",
             "Other species" = "#737373", Backbone = "#242424")
render_tree <- function(collapse, filename, width_mm, height_mm, overview = FALSE,
                        terminal_groups = NULL) {
  clade_view <- !is.null(terminal_groups)
  edges <- data.frame(parent = integer(), child = integer())
  leaves <- integer()
  visit <- function(n) {
    if (n <= nt || n %in% collapse) {leaves <<- c(leaves, n); return(invisible(NULL))}
    cc <- tree$edge[tree$edge[, 1] == n, 2]
    for (child in cc) {
      edges <<- rbind(edges, data.frame(parent = n, child = child))
      visit(child)
    }
  }
  root_node <- setdiff(tree$edge[, 1], tree$edge[, 2])[1]
  visit(root_node)
  dd <- nodes
  dd$y <- NA_real_
  dd$y[leaves] <- rev(seq_along(leaves))
  assign_y <- function(n) {
    if (is.finite(dd$y[n])) return(dd$y[n])
    cc <- edges$child[edges$parent == n]
    dd$y[n] <<- mean(vapply(cc, assign_y, numeric(1)))
    dd$y[n]
  }
  assign_y(root_node)
  dd <- dd[is.finite(dd$y), ]
  getv <- function(i, field) dd[[field]][match(i, dd$node)]
  h <- transform(edges, x = getv(parent, "age"), xend = getv(child, "age"),
                 y = getv(child, "y"), yend = getv(child, "y"), group = getv(child, "group"))
  v <- do.call(rbind, lapply(unique(edges$parent), function(n) {
    yy <- getv(edges$child[edges$parent == n], "y")
    data.frame(x = getv(n, "age"), xend = getv(n, "age"), y = min(yy), yend = max(yy), group = getv(n, "group"))
  }))
  label_data <- dd[match(leaves, dd$node), ]
  if (overview) {
    groups <- if (clade_view) terminal_groups else major
    label_data$label <- groups$label[match(label_data$node, groups$node)]
    stopifnot(!anyNA(label_data$label))
    label_data$label <- paste0(label_data$label, " (n = ", label_data$count,
      ifelse(clade_view & label_data$count > 1, paste0("; crown ", sprintf("%.3f", label_data$age)), ""), ")")
  }
  triangles <- do.call(rbind, lapply(collapse, function(n) {
    d <- dd[dd$node == n, ]
    data.frame(node = n, x = c(d$age, 0, 0), y = d$y + c(0, -.20, .20), group = d$group)
  }))
  selected <- if (overview) dd[dd$age > 0, ] else
    dd[dd$parameter %in% c(named$parameter, "t_n135", "t_n137", "t_n241"), ]
  # Intervals are in data coordinates and are always present for the same nodes
  # as the numeric median-age labels. Tip/group counts refer to sampled genomes.
  selected$age_label <- sprintf("%.3f", selected$age)
  selected$label_x <- selected$age - if (overview) .015 else .010
  selected$label_y <- selected$y + if (overview) .15 else .42
  selected$label_hjust <- 0
  if (overview) {
    selected$label_y[selected$node %in% collapse] <- selected$y[selected$node %in% collapse] + .32
    i <- selected$parameter == "t_n136"
    selected$label_y[i] <- selected$y[i] - .21
  } else {
    # Move these labels into adjacent blank space; no leader crosses a branch.
    i <- selected$parameter %in% c("t_n135", "t_n147", "t_n223")
    selected$label_x[i] <- selected$age[i] + .020
    selected$label_hjust[i] <- 1
    i <- selected$parameter == "t_n184"
    selected$label_x[i] <- selected$age[i] - .085
  }
  age_labels <- if (clade_view) selected[!selected$node %in% collapse, ] else selected
  if (clade_view) {
    age_labels$label_y <- age_labels$y + .29
    age_labels$label_x <- age_labels$age - .014
  }
  xmax <- max(selected$high) * 1.045
  xmin <- if (clade_view) -1.18 else if (overview) -.77 else -1.25
  if (clade_view) {
    # Place labels in nearby blank space, checking conservative physical text
    # rectangles against all branches, intervals, triangles and earlier labels.
    # The final PDF receives an independent rendered-geometry check as well.
    px <- (width_mm / 25.4 * 72 - 22) / (xmax - xmin)
    py <- (height_mm / 25.4 * 72 - 105) / (length(leaves) + .05)
    tw <- 20 / px; th <- 8.4 / py
    obstacles <- rbind(
      data.frame(xlo = pmin(h$x, h$xend), xhi = pmax(h$x, h$xend),
                 ylo = h$y - .035, yhi = h$y + .035),
      data.frame(xlo = v$x - .004, xhi = v$x + .004,
                 ylo = pmin(v$y, v$yend), yhi = pmax(v$y, v$yend)),
      data.frame(xlo = selected$low, xhi = selected$high,
                 ylo = selected$y - 4.5 / py, yhi = selected$y + 4.5 / py),
      data.frame(xlo = 0, xhi = getv(collapse, "age"),
                 ylo = getv(collapse, "y") - .22, yhi = getv(collapse, "y") + .22))
    candidates <- expand.grid(dx = c(.018, .055, .10, .15, .23, .32, .42),
      dy = c(.31, -.31, .49, -.49, .68, -.68, .87, -.87, 1.10, -1.10, 1.35, -1.35), side = c(0, 1))
    candidates$distance <- (candidates$dx * px)^2 + (candidates$dy * py)^2
    candidates <- candidates[order(candidates$distance), ]
    for (i in order(age_labels$age, decreasing = TRUE)) {
      found <- FALSE
      for (j in seq_len(nrow(candidates))) {
        c <- candidates[j, ]; yy <- age_labels$y[i] + c$dy
        xx <- age_labels$age[i] + if (c$side == 0) -c$dx else c$dx
        box <- data.frame(xlo = if (c$side == 0) xx - tw else xx,
          xhi = if (c$side == 0) xx else xx + tw,
          ylo = yy - th / 2, yhi = yy + th / 2)
        overlap <- obstacles$xlo <= box$xhi & obstacles$xhi >= box$xlo &
          obstacles$ylo <= box$yhi & obstacles$yhi >= box$ylo
        if (!any(overlap) && box$ylo > .55 && box$yhi < length(leaves) + .5 &&
            box$xhi < xmax && box$xlo > 0) {
          age_labels$label_x[i] <- xx; age_labels$label_y[i] <- yy
          age_labels$label_hjust[i] <- c$side
          obstacles <- rbind(obstacles, box); found <- TRUE; break
        }
      }
      if (!found) stop("No clear label position for ", age_labels$parameter[i])
    }
  }
  p <- ggplot() +
    geom_segment(data = selected, aes(x = high, xend = low, y = y, yend = y),
                 colour = "#CAD1D8", linewidth = if (overview) 2.8 else 1.5, lineend = "butt")
  if (clade_view) {
    # Thin callout lines make the node association explicit after moving labels.
    leaders <- age_labels
    leaders$xlo <- ifelse(leaders$label_hjust == 0, leaders$label_x - 18.5 / px, leaders$label_x - 1 / px)
    leaders$xhi <- ifelse(leaders$label_hjust == 0, leaders$label_x + 1 / px, leaders$label_x + 18.5 / px)
    leaders$xend <- pmin(pmax(leaders$age, leaders$xlo), leaders$xhi)
    leaders$yend <- pmin(pmax(leaders$y, leaders$label_y - 4.7 / py), leaders$label_y + 4.7 / py)
    p <- p + geom_segment(data = leaders, aes(x = age, xend = xend, y = y, yend = yend),
                         colour = "#777777", linewidth = .18)
    write.table(age_labels, file.path(out, paste0(filename, "_backbone_label_positions.tsv")),
                sep = "\t", row.names = FALSE, quote = FALSE)
  }
  if (length(collapse)) p <- p + geom_polygon(data = triangles,
    aes(x, y, group = node, fill = group), alpha = .20, colour = NA)
  p <- p +
    geom_segment(data = h, aes(x = x, xend = xend, y = y, yend = yend, colour = group), linewidth = .35) +
    geom_segment(data = v, aes(x = x, xend = xend, y = y, yend = yend, colour = group), linewidth = .35) +
    geom_point(data = selected, aes(age, y), size = 1, colour = "#242424") +
    geom_text(data = age_labels, aes(label_x, label_y, label = age_label, hjust = label_hjust),
              size = if (overview) 2.45 else 1.95, family = "Helvetica", colour = "#242424") +
    geom_text(data = label_data, aes(x = -.035, y = y, label = label, colour = group),
              hjust = 0, size = if (overview) 2.6 else 1.95, family = "Helvetica") +
    scale_colour_manual(values = colours, guide = "none") +
    scale_fill_manual(values = colours, guide = "none") +
    scale_x_reverse(limits = c(xmax, xmin), breaks = c(0, .5, 1, 1.5),
                    labels = c("0", "0.5", "1.0", "1.5"), expand = expansion(mult = 0)) +
    scale_y_continuous(limits = c(.5, length(leaves) + .55), expand = expansion(mult = 0)) +
    labs(x = "Time before present (million years)", y = NULL,
      title = if (clade_view) "Dated tree: 22 guttatus clades and three other species" else
        if (overview) "Calibrated tree: major lineages" else "Calibrated tree: all 134 ingroup samples",
      subtitle = "500 single-copy genes; fixed topology; MCMCtree posterior medians",
      caption = paste0("Node labels: median age (Ma); grey bars: 95% equal-tail credible intervals.\n",
        if (clade_view) "Triangles collapse sampled clades; crown ages appear in terminal labels. S_stony has one sample.\n" else
        if (overview) "Triangles collapse sampled lineage crowns; they do not show all within-lineage branching.\n" else
          "Median ages and intervals highlighted for named clade crowns and major backbone nodes; all 133 nodes are in the table.\n",
        "Porch used for rooting, then excluded from dating. These are sequence MRCA ages, not demographic split times.")) +
    theme_classic(base_size = 7, base_family = "Helvetica") +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(),
      axis.line.x = element_blank(), axis.text.x = element_text(size = 7),
      axis.title.x = element_text(size = 7.5),
      plot.title = element_text(size = 10, face = "bold"), plot.subtitle = element_text(size = 7),
      plot.caption = element_text(size = 6, hjust = 0, lineheight = 1.25),
      plot.margin = margin(7, 8, 7, 7))
  # One plotting panel per exported figure: the multi-panel alignment gate is
  # not applicable. Different full-tree/overview heights preserve tip legibility.
  stem <- file.path(out, filename)
  w <- width_mm / 25.4; hh <- height_mm / 25.4
  grDevices::pdf(paste0(stem, ".pdf"), width = w, height = hh, family = "Helvetica", useDingbats = FALSE)
  print(p + theme(text = element_text(family = "Helvetica"))); dev.off()
  svglite::svglite(paste0(stem, ".svg"), width = w, height = hh); print(p); dev.off()
  ragg::agg_png(paste0(stem, ".png"), width = w, height = hh, units = "in", res = 300); print(p); dev.off()
  ragg::agg_tiff(paste0(stem, ".tiff"), width = w, height = hh, units = "in", res = 600, compression = "lzw"); print(p); dev.off()
  write.table(dd, paste0(stem, "_nodes.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(selected, paste0(stem, "_labelled_node_ages.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(h, paste0(stem, "_edges.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  if (clade_view) {
    map <- data.frame(group = terminal_groups$group, label = terminal_groups$label,
      parameter = getv(terminal_groups$node, "parameter"), n_samples = getv(terminal_groups$node, "count"),
      crown_median_Ma = getv(terminal_groups$node, "age"),
      crown_025_Ma = getv(terminal_groups$node, "low"), crown_975_Ma = getv(terminal_groups$node, "high"),
      members = vapply(terminal_groups$node, function(n) paste(descendants(n), collapse = ","), character(1)))
    map <- map[match(leaves, terminal_groups$node), ]
    write.table(map, paste0(stem, "_clade_memberships.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
    # Terminal lineages extend to the present; collapsed crown ages are retained
    # separately. Between-lineage node ages are unchanged from the full tree.
    newick <- function(n, parent_age = NULL) {
      hgt <- getv(n, "age")
      if (n %in% leaves) {
        group <- terminal_groups$group[match(n, terminal_groups$node)]
        body <- paste0(group, "[&n_samples=", getv(n, "count"), ",crown_age_Ma=", hgt, "]")
        hgt <- 0
      } else {
        cc <- edges$child[edges$parent == n]
        body <- paste0("(", paste(vapply(cc, function(child) newick(child, hgt), character(1)), collapse = ","),
          ")[&age_Ma=", hgt, ",age95_Ma={", getv(n, "low"), ",", getv(n, "high"), "}]")
      }
      if (!is.null(parent_age)) body <- paste0(body, ":", format(parent_age - hgt, digits = 12, scientific = FALSE))
      body
    }
    writeLines(paste0(newick(root_node), ";"), paste0(stem, "_25_lineages_Ma.nwk"))
  }
  list(filename = filename, n_displayed_terminals = length(leaves), n_labelled_nodes = nrow(selected),
       n_backbone_numeric_labels = nrow(age_labels),
       width_mm = width_mm, height_mm = height_mm, alignment = "Not applicable: single plotting panel")
}
only_clades <- length(args) > 1 && args[[2]] == "--clades-only"
figures <- if (only_clades) fromJSON(file.path(out, "render_manifest.json"), simplifyVector = FALSE)$figures else
  list(render_tree(major$node, "01_dated_tree_major_lineages", 183, 123, TRUE),
       render_tree(integer(), "02_dated_tree_all_samples", 250, 560, FALSE))
figures <- Filter(function(x) x$filename != "03_dated_tree_22_clades_outgroups", figures)
figures <- c(figures, list(render_tree(clade_groups$node, "03_dated_tree_22_clades_outgroups", 210, 270,
                                     TRUE, clade_groups)))
write_json(list(backend = "R", figures = figures,
  all_134_samples_in_full_tree = TRUE, inference_changed = FALSE,
  interval = "95% equal-tail posterior credible interval", point = "Posterior median",
  version = R.version.string), file.path(out, "render_manifest.json"), pretty = TRUE, auto_unbox = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out, "R_sessionInfo.txt"))
