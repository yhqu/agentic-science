# plot_cluster_heatmap.R
#
# Purpose:
#   Produce a ComplexHeatmap (when available) or pheatmap of the top-variance
#   features × samples, with samples grouped by cluster and optional column
#   annotations.
#
# Inputs:
#   data            : numeric matrix, samples x features
#   cluster_labels  : integer vector, one per sample (0-indexed OK)
#   annotation      : optional data.frame, rows = sample_id, columns = annotation tracks
#   output_dir      : where to write the PNG (default "clustering_out")
#   top_n_features  : top variance features to display (default 50)
#
# Outputs:
#   PNG at output_dir/heatmap.png; prints the file path on success.
#
# Example:
#   source("scripts/plot_cluster_heatmap.R")
#   plot_cluster_heatmap(ds$data, res$cluster_labels,
#                        annotation = ds$metadata[, "cell_type", drop = FALSE],
#                        output_dir = "out")

plot_cluster_heatmap <- function(data,
                                 cluster_labels,
                                 annotation     = NULL,
                                 output_dir     = "clustering_out",
                                 top_n_features = 50L) {
  if (!is.matrix(data)) data <- as.matrix(data)
  if (length(cluster_labels) != nrow(data))
    stop("cluster_labels length must match nrow(data)")

  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  out_path <- file.path(output_dir, "heatmap.png")

  # Top-variance feature selection
  feat_var <- apply(data, 2, var)
  keep     <- order(feat_var, decreasing = TRUE)[seq_len(min(top_n_features, ncol(data)))]
  mat      <- t(data[, keep, drop = FALSE])    # features x samples for heatmap orientation

  cluster_labels <- as.character(cluster_labels)
  order_idx      <- order(cluster_labels)
  mat            <- mat[, order_idx, drop = FALSE]
  ordered_labels <- cluster_labels[order_idx]

  have_complex <- requireNamespace("ComplexHeatmap", quietly = TRUE)
  if (have_complex) {
    cat("using ComplexHeatmap\n")
    column_anno <- list(cluster = ordered_labels)
    if (!is.null(annotation)) {
      annotation <- annotation[colnames(mat), , drop = FALSE]
      for (col in colnames(annotation))
        column_anno[[col]] <- as.character(annotation[[col]])
    }
    ha <- ComplexHeatmap::HeatmapAnnotation(df = data.frame(column_anno, check.names = FALSE))
    h  <- ComplexHeatmap::Heatmap(
      mat,
      name                  = "z-score",
      cluster_columns       = FALSE,
      cluster_rows          = TRUE,
      show_column_names     = FALSE,
      show_row_names        = FALSE,
      top_annotation        = ha,
      use_raster            = TRUE
    )
    png(out_path, width = 1600, height = 1000, res = 150)
    ComplexHeatmap::draw(h)
    dev.off()
  } else if (requireNamespace("pheatmap", quietly = TRUE)) {
    cat("ComplexHeatmap not installed; using pheatmap\n")
    anno_df <- data.frame(cluster = ordered_labels,
                          row.names = colnames(mat))
    if (!is.null(annotation)) {
      annotation <- annotation[colnames(mat), , drop = FALSE]
      anno_df    <- cbind(anno_df, annotation)
    }
    png(out_path, width = 1600, height = 1000, res = 150)
    pheatmap::pheatmap(mat,
                       cluster_cols      = FALSE,
                       show_rownames     = FALSE,
                       show_colnames     = FALSE,
                       annotation_col    = anno_df)
    dev.off()
  } else {
    stop("Install ComplexHeatmap (Bioconductor) or pheatmap (CRAN) first")
  }

  cat(sprintf("[OK] heatmap written to %s\n", out_path))
  invisible(out_path)
}
