#' Heatmap of module eigengenes (scaled per-row) across samples.
#'
#' If a `meta` data.frame is supplied with a categorical column, that column
#' is shown as a top annotation strip.

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

source_helpers_once <- function() {
  if (!exists("save_complex_heatmap", inherits = TRUE)) {
    src <- file.path(dirname(sys.frame(1)$ofile %||% "."), "plotting_helpers.R")
    if (file.exists(src)) source(src, local = parent.frame())
  }
}


plot_eigengene_heatmap <- function(MEs, meta = NULL,
                                   annotation_col = NULL,
                                   output_file = "eigengene_heatmap") {
  source_helpers_once()

  # z-score each row (eigengene) so colour spans -2..+2 reliably
  MEs_z <- t(scale(t(MEs)))

  top_anno <- NULL
  if (!is.null(meta) && !is.null(annotation_col) && annotation_col %in% colnames(meta)) {
    fac <- as.character(meta[[annotation_col]])
    levels_ <- sort(unique(fac))
    pal <- setNames(grDevices::hcl.colors(length(levels_), palette = "Set 2"), levels_)
    top_anno <- HeatmapAnnotation(
      .x = fac, col = setNames(list(pal), annotation_col),
      annotation_label = annotation_col
    )
  }

  build_ht <- function() {
    Heatmap(
      MEs_z,
      name = "z(eigengene)",
      col  = colorRamp2(c(-2, 0, 2), c("steelblue", "white", "firebrick")),
      top_annotation = top_anno,
      cluster_rows = TRUE, cluster_columns = TRUE,
      show_column_names = FALSE,
      row_names_side = "left",
      column_title = "Module Eigengene Expression",
      heatmap_legend_param = list(at = c(-2, -1, 0, 1, 2))
    )
  }
  save_complex_heatmap(build_ht, sub("\\.(png|svg)$", "", output_file),
                      width = 12, height = max(4, 0.4 * nrow(MEs_z)))
}
