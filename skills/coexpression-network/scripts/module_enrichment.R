#' Per-module GO enrichment via clusterProfiler.
#'
#' Auto-installs the right OrgDb for the requested organism if needed.
#' Returns a list keyed by module color, each entry a data.frame of GO
#' results (BP by default).

module_enrichment <- function(gene_info,
                              organism = "human",
                              modules = NULL,
                              ont = "BP",
                              pvalue_cutoff = 0.05,
                              qvalue_cutoff = 0.10) {

  if (length(getOption("repos")) == 0 ||
      identical(getOption("repos")[["CRAN"]], "@CRAN@")) {
    options(repos = c(CRAN = "https://cloud.r-project.org"))
  }

  orgmap <- c(
    human     = "org.Hs.eg.db",
    mouse     = "org.Mm.eg.db",
    rat       = "org.Rn.eg.db",
    zebrafish = "org.Dr.eg.db",
    fly       = "org.Dm.eg.db",
    worm      = "org.Ce.eg.db",
    yeast     = "org.Sc.sgd.db"
  )
  if (!(organism %in% names(orgmap))) {
    stop(sprintf("Unsupported organism %s; choose one of: %s",
                 organism, paste(names(orgmap), collapse = ", ")))
  }
  pkg <- orgmap[[organism]]

  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    message("Installing clusterProfiler…")
    BiocManager::install("clusterProfiler", update = FALSE, ask = FALSE)
  }
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message(sprintf("Installing %s …", pkg))
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
  library(clusterProfiler)
  library(pkg, character.only = TRUE)
  orgDb <- get(pkg)

  if (is.null(modules)) {
    modules <- setdiff(unique(gene_info$module), "grey")
  }
  message(sprintf("Running %s GO enrichment for %d modules", organism, length(modules)))

  results <- list()
  for (mod in modules) {
    genes <- gene_info$gene[gene_info$module == mod]
    message(sprintf("  %s: %d genes", mod, length(genes)))
    res <- tryCatch({
      ego <- enrichGO(
        gene          = genes,
        OrgDb         = orgDb,
        keyType       = "SYMBOL",
        ont           = ont,
        pAdjustMethod = "BH",
        pvalueCutoff  = pvalue_cutoff,
        qvalueCutoff  = qvalue_cutoff
      )
      if (!is.null(ego) && nrow(ego) > 0) {
        message(sprintf("    ✓ %d enriched terms; top: %s",
                        nrow(ego), ego@result$Description[1]))
        list(GO = as.data.frame(ego))
      } else {
        message("    (no significant terms)")
        NULL
      }
    }, error = function(e) {
      message(sprintf("    ✗ enrichment failed: %s", conditionMessage(e)))
      NULL
    })
    if (!is.null(res)) results[[mod]] <- res
  }

  if (length(results) == 0)
    warning("No enrichment results — check organism, key type, and gene-symbol format.")
  results
}
