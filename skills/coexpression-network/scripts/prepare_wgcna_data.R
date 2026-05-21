#' Read user expression + metadata files into WGCNA-ready form.
#'
#' Reads a genes × samples expression matrix (CSV / TSV), transposes to
#' samples × genes, runs `goodSamplesGenes`, optionally subsets to the
#' top-N most variable genes, and joins clinical traits.
#'
#' @param expr_file Path to expression file (CSV or TSV, header, gene names in column 1)
#' @param meta_file Path to metadata file (rownames must match sample column names)
#' @param top_n_genes Keep this many most-variable genes (NULL = keep all)
#' @return list with `datExpr` (samples × genes) and `meta`

prepare_wgcna_data <- function(expr_file, meta_file, top_n_genes = 5000) {
  if (!requireNamespace("WGCNA", quietly = TRUE)) {
    stop("WGCNA not installed; see scripts/load_example_data.R for auto-install snippet")
  }
  library(WGCNA)

  # Detect delimiter from extension
  sep <- if (grepl("\\.tsv$|\\.txt$", expr_file, ignore.case = TRUE)) "\t" else ","

  message(sprintf("Reading expression matrix from %s", expr_file))
  expr <- read.table(expr_file, sep = sep, header = TRUE, row.names = 1,
                     check.names = FALSE, stringsAsFactors = FALSE)
  message(sprintf("  raw shape: %d genes × %d samples", nrow(expr), ncol(expr)))

  # Transpose: WGCNA expects samples × genes
  datExpr <- as.data.frame(t(expr))

  # Standard QC
  gsg <- goodSamplesGenes(datExpr, verbose = 1)
  if (!gsg$allOK) {
    if (sum(!gsg$goodGenes) > 0)
      message(sprintf("  dropping %d genes failing goodSamplesGenes", sum(!gsg$goodGenes)))
    if (sum(!gsg$goodSamples) > 0)
      message(sprintf("  dropping %d samples failing goodSamplesGenes", sum(!gsg$goodSamples)))
    datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
  }

  # Variable-gene filter
  if (!is.null(top_n_genes) && top_n_genes < ncol(datExpr)) {
    cv <- apply(datExpr, 2, function(x) sd(x, na.rm = TRUE) / abs(mean(x, na.rm = TRUE)))
    keep <- names(sort(cv, decreasing = TRUE))[seq_len(top_n_genes)]
    datExpr <- datExpr[, keep]
    message(sprintf("  keeping top-%d most variable genes by CV", top_n_genes))
  }

  message(sprintf("Reading metadata from %s", meta_file))
  msep <- if (grepl("\\.tsv$|\\.txt$", meta_file, ignore.case = TRUE)) "\t" else ","
  meta <- read.table(meta_file, sep = msep, header = TRUE, row.names = 1,
                     check.names = FALSE, stringsAsFactors = FALSE)

  common <- intersect(rownames(datExpr), rownames(meta))
  if (length(common) < 15) {
    stop(sprintf(
      "Only %d samples in common between expression matrix and metadata",
      length(common)
    ))
  }
  datExpr <- datExpr[common, ]
  meta    <- meta[common, , drop = FALSE]

  message(sprintf("✓ Prepared: %d samples × %d genes (%d traits)",
                  nrow(datExpr), ncol(datExpr), ncol(meta)))
  list(datExpr = datExpr, meta = meta)
}
