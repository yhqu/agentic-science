#' Identify hub genes within each module.
#'
#' Computes intramodular connectivity (`kWithin`), module membership (`MM`),
#' and a combined `hub_score = |MM| * kWithin` for each gene. Returns:
#'   - `gene_info`: per-gene table with module assignment, connectivity, MM
#'   - `hub_genes`: list keyed by module color with the top-N hubs each.

library(WGCNA)


identify_hub_genes <- function(datExpr, module_colors, power, n_hub = 10) {
  MEs <- moduleEigengenes(datExpr, colors = module_colors)$eigengenes
  mm  <- as.data.frame(cor(datExpr, MEs, use = "p"))
  colnames(mm) <- gsub("^ME", "MM_", colnames(mm))

  adj <- adjacency(datExpr, power = power, type = "signed")
  conn <- intramodularConnectivity(adj, module_colors)

  gene_info <- data.frame(
    gene    = colnames(datExpr),
    module  = module_colors,
    kWithin = conn$kWithin,
    kOut    = conn$kOut,
    kTotal  = conn$kTotal,
    stringsAsFactors = FALSE
  )
  gene_info <- cbind(gene_info, mm)

  hub_list <- list()
  for (mod in setdiff(unique(module_colors), "grey")) {
    rows <- gene_info[gene_info$module == mod, , drop = FALSE]
    col  <- paste0("MM_", mod)
    if (!(col %in% colnames(rows))) next
    rows$hub_score <- abs(rows[[col]]) * rows$kWithin
    rows <- rows[order(-rows$hub_score), , drop = FALSE]
    hub_list[[mod]] <- head(rows, n_hub)
  }
  message(sprintf("✓ Hub-gene tables computed for %d modules", length(hub_list)))

  list(gene_info = gene_info, hub_genes = hub_list)
}
