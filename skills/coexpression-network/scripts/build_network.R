#' Build a signed co-expression network and detect modules in one step.
#'
#' Wraps `WGCNA::blockwiseModules` with sensible defaults: signed TOM, signed
#' adjacency, minimum module size 30, eigengene-based module merging at
#' correlation > 0.75 (`mergeCutHeight = 0.25`). Returns the network object,
#' the module-color vector aligned to the columns of `datExpr`, and the
#' numeric module labels.

library(WGCNA)


build_network <- function(datExpr,
                          power,
                          min_module_size = 30,
                          merge_cut_height = 0.25,
                          network_type = "signed",
                          cor_type = "pearson",
                          max_block_size = 5000) {
  message(sprintf(
    "Building %s network: power=%d minModuleSize=%d mergeCutHeight=%.2f",
    network_type, power, min_module_size, merge_cut_height
  ))

  net <- blockwiseModules(
    datExpr,
    power             = power,
    TOMType           = network_type,
    networkType       = network_type,
    corType           = cor_type,
    maxBlockSize      = max_block_size,
    minModuleSize     = min_module_size,
    reassignThreshold = 0,
    mergeCutHeight    = merge_cut_height,
    numericLabels     = TRUE,
    pamRespectsDendro = FALSE,
    saveTOMs          = FALSE,
    verbose           = 3
  )

  module_colors <- labels2colors(net$colors)
  names(module_colors) <- colnames(datExpr)

  n_modules <- length(unique(module_colors)) - as.integer("grey" %in% module_colors)
  message(sprintf("✓ Detected %d modules (plus grey/unassigned)", n_modules))
  print(table(module_colors))

  list(
    net = net,
    module_colors = module_colors,
    module_labels = net$colors
  )
}
