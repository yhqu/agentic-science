#' Export every standard WGCNA artefact: CSV tables and persistent RDS objects.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

export_all <- function(results, output_dir = "wgcna_results") {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  message(sprintf("Exporting WGCNA results to %s", output_dir))

  # gene-module table
  gi <- results$hub_results$gene_info
  write.csv(gi, file.path(output_dir, "wgcna_gene_modules.csv"), row.names = FALSE)
  message("  → wgcna_gene_modules.csv")

  # hubs (one table, with module + rank)
  if (length(results$hub_results$hub_genes) > 0) {
    hubs <- do.call(rbind, lapply(names(results$hub_results$hub_genes), function(mod) {
      df <- results$hub_results$hub_genes[[mod]]
      df$rank <- seq_len(nrow(df))
      df
    }))
    write.csv(hubs, file.path(output_dir, "wgcna_hub_genes.csv"), row.names = FALSE)
    message("  → wgcna_hub_genes.csv")
  }

  # module-trait
  write.csv(results$trait_results$results,
            file.path(output_dir, "wgcna_module_trait_cor.csv"),
            row.names = FALSE)
  message("  → wgcna_module_trait_cor.csv")

  # eigengenes
  MEs <- results$trait_results$MEs
  MEs$sample <- rownames(MEs)
  write.csv(MEs, file.path(output_dir, "wgcna_eigengenes.csv"), row.names = FALSE)
  message("  → wgcna_eigengenes.csv")

  # RDS persistent objects
  saveRDS(results$network$net, file.path(output_dir, "wgcna_network.rds"))
  saveRDS(results$module_colors, file.path(output_dir, "wgcna_module_colors.rds"))
  saveRDS(results$datExpr, file.path(output_dir, "wgcna_expression_matrix.rds"))
  saveRDS(results, file.path(output_dir, "wgcna_full_results.rds"))
  message("  → wgcna_network.rds, wgcna_module_colors.rds, wgcna_expression_matrix.rds, wgcna_full_results.rds")

  # Plain-text summary
  summary_path <- file.path(output_dir, "wgcna_report.md")
  con <- file(summary_path, "w")
  on.exit(close(con), add = TRUE)
  writeLines(c(
    "# WGCNA Analysis Report",
    "",
    sprintf("- Samples × genes analysed: %d × %d", nrow(results$datExpr), ncol(results$datExpr)),
    sprintf("- Soft-thresholding power:  %d", results$soft_power),
    sprintf("- Modules detected (incl grey): %d",
            length(unique(results$module_colors))),
    "",
    "## Module sizes",
    "",
    paste(capture.output(print(table(results$module_colors))), collapse = "\n"),
    "",
    "## Significant module-trait associations (|r|>0.5, p<0.05)",
    ""
  ), con)
  cor_mat <- results$trait_results$correlations
  p_mat   <- results$trait_results$pvalues
  hits <- which(abs(cor_mat) > 0.5 & p_mat < 0.05, arr.ind = TRUE)
  if (nrow(hits) > 0) {
    for (k in seq_len(nrow(hits))) {
      i <- hits[k, "row"]; j <- hits[k, "col"]
      writeLines(sprintf("- module=%s  trait=%s  r=%.2f  p=%.2g",
                         rownames(cor_mat)[i], colnames(cor_mat)[j],
                         cor_mat[i, j], p_mat[i, j]),
                 con)
    }
  } else {
    writeLines("(none)", con)
  }
  message("  → wgcna_report.md")

  message("\n=== Export Complete ===")
}
