#' Correlate module eigengenes with sample traits.
#'
#' Computes module-trait Pearson correlations (and Student p-values), and
#' renders a ComplexHeatmap of the correlation matrix annotated with both
#' correlation and p-value per cell. Returns a list of eigengenes, the
#' correlation matrix, p-values, and a long-form table.

library(WGCNA)
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
})

source_helpers_once <- function() {
  if (!exists("save_complex_heatmap", inherits = TRUE)) {
    src <- file.path(dirname(sys.frame(1)$ofile %||% "."), "plotting_helpers.R")
    if (file.exists(src)) source(src)
  }
}

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a


correlate_modules_traits <- function(datExpr, module_colors, traits,
                                     output_file = "module_trait_correlation") {
  source_helpers_once()

  # Eigengenes ordered by hierarchical clustering of similarity
  MEs <- moduleEigengenes(datExpr, colors = module_colors)$eigengenes
  MEs <- orderMEs(MEs)

  # Coerce non-numeric trait columns to numeric
  traits_num <- as.data.frame(lapply(traits, function(x) {
    if (is.factor(x) || is.character(x)) as.numeric(as.factor(x))
    else as.numeric(x)
  }))
  rownames(traits_num) <- rownames(traits)

  cor_mat <- cor(MEs, traits_num, use = "pairwise.complete.obs")
  pval_mat <- corPvalueStudent(cor_mat, nrow(datExpr))

  # Heatmap with cell-by-cell annotation: corr (p)
  text_mat <- matrix(
    paste0(signif(cor_mat, 2), "\n(", signif(pval_mat, 1), ")"),
    nrow = nrow(cor_mat)
  )
  col_fun <- colorRamp2(c(-1, 0, 1), c("steelblue", "white", "firebrick"))

  build_ht <- function() {
    Heatmap(
      cor_mat,
      name = "Correlation",
      col  = col_fun,
      cluster_rows = FALSE, cluster_columns = FALSE,
      row_names_side = "left", column_names_side = "bottom",
      column_title = "Module-Trait Correlations",
      cell_fun = function(j, i, x, y, width, height, fill) {
        grid.text(text_mat[i, j], x, y, gp = gpar(fontsize = 8))
      },
      heatmap_legend_param = list(at = c(-1, -0.5, 0, 0.5, 1))
    )
  }
  if (exists("save_complex_heatmap")) {
    save_complex_heatmap(build_ht, sub("\\.(png|svg)$", "", output_file),
                        width = max(8, ncol(traits) * 1.5),
                        height = max(6, nrow(cor_mat) * 0.4))
  }

  # Long-form table
  long <- data.frame(module = rownames(cor_mat), stringsAsFactors = FALSE)
  for (tr in colnames(cor_mat)) {
    long[[paste0(tr, "_cor")]] <- cor_mat[, tr]
    long[[paste0(tr, "_pval")]] <- pval_mat[, tr]
  }

  list(
    MEs = MEs,
    correlations = cor_mat,
    pvalues = pval_mat,
    results = long
  )
}
