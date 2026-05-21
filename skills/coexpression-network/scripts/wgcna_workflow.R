#' End-to-end WGCNA pipeline.
#'
#' Orchestrates the helpers in this directory:
#'   1. soft-power selection
#'   2. network construction + module detection
#'   3. module-trait correlation
#'   4. hub-gene identification
#'   5. optional GO enrichment per module
#'
#' Returns a list with every intermediate object so downstream plotting and
#' export scripts can pick it apart without re-running.

library(WGCNA)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a


.script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  arg <- grep("--file=", args, value = TRUE)
  if (length(arg)) return(dirname(normalizePath(sub("--file=", "", arg))))
  if (!is.null(sys.frame(1)$ofile)) return(dirname(sys.frame(1)$ofile))
  "scripts"
}

run_wgcna_analysis <- function(datExpr, meta,
                               traits = NULL,
                               min_module_size = 30,
                               merge_cut_height = 0.25,
                               n_hub = 10,
                               organism = NULL,
                               scripts_dir = NULL) {

  message("\n=== WGCNA pipeline ===\n")
  scripts_dir <- scripts_dir %||% .script_dir()

  source(file.path(scripts_dir, "plotting_helpers.R"), local = TRUE)
  source(file.path(scripts_dir, "pick_soft_power.R"),  local = TRUE)
  source(file.path(scripts_dir, "build_network.R"),    local = TRUE)
  source(file.path(scripts_dir, "correlate_modules_traits.R"), local = TRUE)
  source(file.path(scripts_dir, "identify_hub_genes.R"), local = TRUE)

  message("[1/5] Soft-power selection")
  pwr <- pick_soft_power(datExpr, output_file = "soft_power_selection")
  message(sprintf("  → power=%d\n", pwr$power))

  message("[2/5] Network construction + module detection")
  net <- build_network(datExpr,
                      power = pwr$power,
                      min_module_size = min_module_size,
                      merge_cut_height = merge_cut_height)
  module_colors <- net$module_colors
  n_mod <- length(unique(module_colors)) - as.integer("grey" %in% module_colors)
  message(sprintf("  → %d modules detected\n", n_mod))

  message("[3/5] Module-trait correlation")
  if (is.null(traits)) {
    num_cols <- sapply(meta, is.numeric)
    if (!any(num_cols))
      stop("No numeric trait columns found in metadata; pass traits=… explicitly")
    traits_df <- meta[, num_cols, drop = FALSE]
  } else {
    traits_df <- meta[, traits, drop = FALSE]
  }
  trait_results <- correlate_modules_traits(datExpr, module_colors, traits_df)
  message(sprintf("  → %d traits analysed\n", ncol(traits_df)))

  message("[4/5] Hub-gene identification")
  hub_results <- identify_hub_genes(datExpr, module_colors, pwr$power, n_hub = n_hub)
  message(sprintf("  → top-%d hubs per module\n", n_hub))

  enrichment_results <- NULL
  if (!is.null(organism)) {
    message("[5/5] Per-module GO enrichment")
    source(file.path(scripts_dir, "module_enrichment.R"), local = TRUE)
    enrichment_results <- tryCatch(
      module_enrichment(hub_results$gene_info, organism = organism),
      error = function(e) {
        message(sprintf("  enrichment skipped: %s", conditionMessage(e)))
        NULL
      }
    )
  } else {
    message("[5/5] Skipping enrichment (organism=NULL)")
  }

  message("\n✓ WGCNA analysis completed successfully!\n")

  list(
    datExpr = datExpr,
    meta = meta,
    power_result = pwr,
    soft_power = pwr$power,
    network = net,
    module_colors = module_colors,
    trait_results = trait_results,
    hub_results = hub_results,
    enrichment_results = enrichment_results
  )
}
