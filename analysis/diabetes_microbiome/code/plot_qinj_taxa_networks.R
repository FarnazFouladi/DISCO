# Combined taxa-taxa network containing the top N significant DISCO taxa
# and their significant differential-correlation partners, one panel per group.
# Run: Rscript analysis/diabetes_microbiome/code/plot_qinj_taxa_networks.R
# Optional arguments: input_directory output_directory q_cutoff top_n
# Also supports source("/path/to/DISCO/analysis/diabetes_microbiome/code/plot_qinj_taxa_networks.R").
# q_cutoff selects top DISCO taxa; the edge p cutoff is fixed at 0.05.
# Uses existing DISCO outputs only. Group 1 is control; group 2 is T2D.
# Both panels use the same undirected edges and deterministic node positions.
# Edges use raw differential-correlation p < 0.05, without a differential q filter.
# Selection uses the saved cor_diff table, which retains the DISCO run's
# selected single-group correlation filter; omitted pairs are not recomputed.
# No neighbour-neighbour edges are added unless incident to a selected top taxon.

# Change this number to select how many significant DISCO taxa to highlight.
top_n <- 10L

script_file <- local({
  files <- as.character(unlist(lapply(sys.frames(), function(frame) frame$ofile),
                               use.names = FALSE))
  files <- files[basename(files) == "plot_qinj_taxa_networks.R"]
  if (length(files)) return(normalizePath(tail(files, 1L), mustWork = TRUE))
  args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(args) == 1L)
    return(normalizePath(sub("^--file=", "", args[[1L]]), mustWork = TRUE))
  stop("Use Rscript or source() with the full path to this script.")
})
analysis_dir <- dirname(script_file)
source(file.path(analysis_dir, "qinj_readme_preprocessing.R"), local = TRUE)
sourced <- any(vapply(sys.frames(), function(frame) {
  !is.null(frame$ofile) && identical(basename(frame$ofile), "plot_qinj_taxa_networks.R")
}, logical(1)))
args <- if (sourced) character(0) else commandArgs(trailingOnly = TRUE)
if (length(args) > 4L) {
  stop("Usage: Rscript plot_qinj_taxa_networks.R [input_dir] [output_dir] [q_cutoff] [top_n]")
}
if (length(args) >= 4L) top_n <- suppressWarnings(as.numeric(args[[4L]]))
if (!is.numeric(top_n) || length(top_n) != 1L || !is.finite(top_n) ||
    top_n < 1 || top_n != floor(top_n) || top_n > .Machine$integer.max)
  stop("top_n must be a positive integer.")
top_n <- as.integer(top_n)
top_role <- paste("Top", top_n, "DISCO taxon")
input_dir <- if (length(args) >= 1L) args[[1L]] else file.path(
  dirname(analysis_dir), "results", "taxa"
)
output_dir <- if (length(args) >= 2L) args[[2L]] else file.path(
  dirname(analysis_dir), "results", "taxa_networks"
)
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 first.")
result <- read_qinj_disco_result(file.path(input_dir, "disco_analysis.rds"))
q_cutoff <- if (length(args) >= 3L) {
  suppressWarnings(as.numeric(args[[3L]]))
} else {
  readRDS(file.path(input_dir, "disco_inputs.rds"))$settings$q_value
}
if (!is.numeric(q_cutoff) || length(q_cutoff) != 1L || !is.finite(q_cutoff) ||
    q_cutoff <= 0 || q_cutoff >= 1) stop("q_cutoff must be between 0 and 1.")
if (!all(c("Feature", "DISCO_p", "DISCO_q") %in% names(result$disco)) ||
    !all(c("feature_1", "feature_2", "r1", "r2", "p", "q") %in% names(result$cor_diff))) {
  stop("Input must contain DISCO feature scores and a pairwise cor_diff table.")
}
# This script expects the saved QinJ taxa-only analysis: r1 is control,
# r2 is T2D, as defined by run_qinj_readme_examples.R.
scores <- result$disco
scores <- scores[is.finite(scores$DISCO_p) & is.finite(scores$DISCO_q) & scores$DISCO_q < q_cutoff, ]
scores <- scores[order(scores$DISCO_q, scores$DISCO_p, scores$Feature), , drop = FALSE]
if (nrow(scores) < top_n) stop("Requested ", top_n, " taxa, but only ", nrow(scores),
  " have DISCO q < ", q_cutoff, ". Reduce top_n or change q_cutoff.")
top <- head(scores, top_n)
top$rank <- seq_len(nrow(top))
top$panel <- paste0(top$rank, ". ", top$Feature, "\nDISCO q = ",
                    formatC(top$DISCO_q, format = "g", digits = 3))

pairs <- result$cor_diff
edge_p_cutoff <- 0.05
pairs <- pairs[is.finite(pairs$p) & pairs$p < edge_p_cutoff &
                 is.finite(pairs$r1) & is.finite(pairs$r2), , drop = FALSE]
for (package in c("igraph", "ggrepel")) {
  if (!requireNamespace(package, quietly = TRUE)) stop("Install ", package, " first.")
}
edges <- pairs[pairs$feature_1 %in% top$Feature | pairs$feature_2 %in% top$Feature, , drop = FALSE]
if (!nrow(edges)) stop("No top-taxon pairs pass differential-correlation p < 0.05.")
# Each row in cor_diff is one undirected pair. Deduplicate defensively.
key <- paste(pmin(edges$feature_1, edges$feature_2), pmax(edges$feature_1, edges$feature_2), sep = "\r")
edges <- edges[!duplicated(key), , drop = FALSE]
Feature <- sort(unique(c(top$Feature, edges$feature_1, edges$feature_2)))
graph <- igraph::graph_from_data_frame(edges[, c("feature_1", "feature_2")], directed = FALSE,
                                       vertices = data.frame(name = Feature))
set.seed(2026)
layout <- igraph::layout_with_fr(graph, niter = 4000, grid = "nogrid")
layout <- igraph::norm_coords(layout, xmin = -1, xmax = 1, ymin = -1, ymax = 1)
nodes <- data.frame(Feature = igraph::V(graph)$name, x = layout[, 1], y = layout[, 2])
nodes$role <- ifelse(nodes$Feature %in% top$Feature, top_role, "Partner taxon")
nodes$label <- vapply(nodes$Feature, function(x) paste(strwrap(x, width = 22), collapse = "\n"), "")
nodes$fontface <- ifelse(nodes$Feature %in% top$Feature, "bold", "plain")
start <- match(edges$feature_1, nodes$Feature)
end <- match(edges$feature_2, nodes$Feature)
edges$x <- nodes$x[start]
edges$y <- nodes$y[start]
edges$xend <- nodes$x[end]
edges$yend <- nodes$y[end]
plot_edges <- rbind(transform(edges, group = "Control", r = r1),
                    transform(edges, group = "T2D", r = r2))
plot_nodes <- rbind(transform(nodes, group = "Control"), transform(nodes, group = "T2D"))
plot_edges$group <- factor(plot_edges$group, levels = c("Control", "T2D"))
plot_nodes$group <- factor(plot_nodes$group, levels = c("Control", "T2D"))
plot_edges$abs_r <- abs(plot_edges$r)
plot <- ggplot2::ggplot() +
  ggplot2::geom_segment(
    data = plot_edges,
    ggplot2::aes(x = x, y = y, xend = xend, yend = yend, color = r, linewidth = abs_r),
    alpha = 0.8
  ) +
  ggplot2::geom_point(
    data = plot_nodes,
    ggplot2::aes(x = x, y = y, fill = role, size = role),
    shape = 21, color = "#334155", stroke = 0.8
  ) +
  ggrepel::geom_text_repel(
    data = plot_nodes,
    ggplot2::aes(x = x, y = y, label = label, fontface = fontface),
    seed = 2026, size = 3.1, lineheight = 0.95, box.padding = 0.45,
    point.padding = 0.4, min.segment.length = 0, segment.color = "#94A3B8",
    segment.size = 0.25, max.overlaps = Inf, max.iter = 20000, max.time = 10
  ) +
  ggplot2::facet_wrap(~ group, nrow = 1) +
  ggplot2::scale_fill_manual(name = NULL, values = c(
    stats::setNames("#FBBF24", top_role), "Partner taxon" = "#E2E8F0"
  )) +
  ggplot2::scale_size_manual(values = c(stats::setNames(6, top_role), "Partner taxon" = 3.2), guide = "none") +
  ggplot2::scale_color_gradient2(
    name = "Spearman r", low = "#2563EB", mid = "#E2E8F0", high = "#DC2626",
    midpoint = 0, limits = c(-1, 1), breaks = c(-1, -0.5, 0, 0.5, 1)
  ) +
  ggplot2::scale_linewidth_continuous(name = "|Spearman r|", range = c(0.25, 2.4),
                                      limits = c(0, 1), breaks = c(0.25, 0.5, 0.75)) +
  ggplot2::coord_fixed(xlim = c(-1.55, 1.55), ylim = c(-1.5, 1.5)) +
  ggplot2::labs(
    title = paste("Combined correlation networks of the top", top_n, "DISCO taxa"),
    subtitle = paste0("Top taxa: DISCO q < ", q_cutoff,
                       " | Edges: differential-correlation p < ", edge_p_cutoff,
                       " | ", nrow(nodes), " taxa, ", nrow(edges), " unique pairs per group"),
    caption = paste0(
      "Gold nodes and bold labels: top ", top_n, " taxa ranked by DISCO q, then p. Identical nodes, edges and positions in both groups.\n",
      "Red: positive correlation; blue: negative correlation. Width: |r|. Inputs: robust CLR (zeros left NA), adjusted for gender and BMI within each group.\n",
      "Edges connect a selected top taxon to its differential-correlation partners; presence does not imply within-group significance. Raw edge p-values are unadjusted. Selected DISCO filter: ",
      result$selected_threshold, "."
    )
  ) +
  ggplot2::theme_void(base_size = 12) +
  ggplot2::theme(
    strip.text = ggplot2::element_text(size = 15, face = "bold"),
    strip.background = ggplot2::element_rect(fill = "#F1F5F9", color = NA),
    panel.spacing = grid::unit(1, "lines"), legend.position = "bottom",
    plot.title = ggplot2::element_text(size = 20, face = "bold"),
    plot.subtitle = ggplot2::element_text(size = 11, margin = ggplot2::margin(b = 12)),
    plot.caption = ggplot2::element_text(hjust = 0, size = 9, margin = ggplot2::margin(t = 14)),
    plot.margin = ggplot2::margin(18, 18, 18, 18)
  )
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
base_path <- file.path(output_dir, paste0("top", top_n, "_taxa_combined_control_T2D_networks"))
ggplot2::ggsave(paste0(base_path, ".png"), plot, width = 18, height = 11, dpi = 180, bg = "white")
# Finish the PDF in local temporary storage before copying it to the output folder.
temporary_pdf <- tempfile(fileext = ".pdf")
pdf_path <- paste0(base_path, ".pdf")
ggplot2::ggsave(temporary_pdf, plot, width = 18, height = 11, bg = "white")
if (!file.copy(temporary_pdf, pdf_path, overwrite = TRUE)) stop("Could not replace PDF: ", pdf_path)
unlink(temporary_pdf)
utils::write.csv(nodes, file.path(output_dir, "network_nodes.csv"), row.names = FALSE)
utils::write.csv(edges, file.path(output_dir, "network_edges.csv"), row.names = FALSE)
utils::write.csv(top[, setdiff(names(top), "panel")], file.path(output_dir, "selected_taxa.csv"), row.names = FALSE)
message("Saved paired networks in ", normalizePath(output_dir))
