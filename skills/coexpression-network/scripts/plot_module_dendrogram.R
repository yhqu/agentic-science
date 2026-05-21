#' Plot the gene dendrogram with module-color band beneath.
#'
#' Renders `WGCNA::plotDendroAndColors` for the first block of the
#' `blockwiseModules` result and writes both PNG and SVG (best-effort).

library(WGCNA)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

source_helpers_once <- function() {
  if (!exists("save_plot", inherits = TRUE)) {
    src <- file.path(dirname(sys.frame(1)$ofile %||% "."), "plotting_helpers.R")
    if (file.exists(src)) source(src, local = parent.frame())
  }
}


plot_module_dendrogram <- function(net, module_colors,
                                   output_file = "module_dendrogram") {
  source_helpers_once()

  draw <- function() {
    block_genes <- net$blockGenes[[1]]
    plotDendroAndColors(
      net$dendrograms[[1]],
      module_colors[block_genes],
      "Module",
      dendroLabels = FALSE,
      addGuide     = TRUE,
      guideHang    = 0.05,
      main         = "Gene Dendrogram and Module Colors",
      hang         = 0.03
    )
  }
  save_plot(draw, sub("\\.(png|svg)$", "", output_file),
            width = 12, height = 7, res = 300)
}
