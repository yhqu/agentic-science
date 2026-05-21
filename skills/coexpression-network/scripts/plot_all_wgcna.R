#' Generate all standard WGCNA visualizations for a results object.
#'
#' Dispatches to: soft-power diagnostic (already saved during selection),
#' module dendrogram, module-trait heatmap (already saved during correlation),
#' eigengene heatmap, and hub-gene bar plot.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

.script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  arg <- grep("--file=", args, value = TRUE)
  if (length(arg)) return(dirname(normalizePath(sub("--file=", "", arg))))
  if (!is.null(sys.frame(1)$ofile)) return(dirname(sys.frame(1)$ofile))
  "scripts"
}

plot_all_wgcna <- function(results, output_dir = "wgcna_results",
                            scripts_dir = NULL) {
  scripts_dir <- scripts_dir %||% .script_dir()
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  setwd_old <- getwd()
  on.exit(setwd(setwd_old), add = TRUE)

  source(file.path(scripts_dir, "plotting_helpers.R"),         local = TRUE)
  source(file.path(scripts_dir, "plot_module_dendrogram.R"),   local = TRUE)
  source(file.path(scripts_dir, "plot_eigengene_heatmap.R"),   local = TRUE)
  source(file.path(scripts_dir, "plot_hub_genes.R"),           local = TRUE)

  setwd(output_dir)
  message(sprintf("Writing plots into %s", getwd()))

  message("[1/3] Module dendrogram")
  plot_module_dendrogram(results$network$net, results$module_colors,
                         output_file = "module_dendrogram")

  message("[2/3] Eigengene heatmap")
  meta <- results$meta
  ann <- NULL
  if (!is.null(meta)) {
    char_cols <- sapply(meta, function(x) is.character(x) || is.factor(x))
    if (any(char_cols)) ann <- names(char_cols)[which(char_cols)[1]]
  }
  plot_eigengene_heatmap(results$trait_results$MEs,
                         meta = meta, annotation_col = ann,
                         output_file = "eigengene_heatmap")

  message("[3/3] Hub-gene bar plot")
  plot_hub_genes(results$hub_results$hub_genes,
                 output_file = "hub_genes_barplot")

  message("✓ All WGCNA plots generated successfully!")
}
