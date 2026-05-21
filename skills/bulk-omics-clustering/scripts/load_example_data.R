# load_example_data.R
#
# Purpose:
#   Load the authentic ALL (Acute Lymphoblastic Leukemia) dataset from
#   the Bioconductor `ALL` package, restricted to the top variable
#   features and presented as a samples-by-features matrix.
#
# Inputs:
#   n_top_features : integer; number of most variable features to keep (default 1000).
#
# Outputs:
#   A list with:
#     data           : matrix, samples x features, z-scored
#     sample_names   : character vector
#     feature_names  : character vector
#     metadata       : data.frame with cell_type (B/T) and bt_subtype
#
# Example:
#   source("scripts/load_example_data.R")
#   ds <- load_example_clustering_data()

.ensure_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (length(getOption("repos")) == 0 || identical(unname(getOption("repos")["CRAN"]), "@CRAN@"))
      options(repos = c(CRAN = "https://cloud.r-project.org"))
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
    message(sprintf("Installing %s ...", pkg))
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
  invisible(NULL)
}

load_example_clustering_data <- function(n_top_features = 1000L) {
  .ensure_pkg("ALL")
  .ensure_pkg("Biobase")

  ALL <- NULL
  data("ALL", package = "ALL", envir = environment())
  if (is.null(ALL)) stop("ALL dataset failed to load")

  expr <- Biobase::exprs(ALL)
  meta <- Biobase::pData(ALL)

  # Cell type: "B"-prefixed or "T"-prefixed in BT column
  cell_type  <- substr(as.character(meta$BT), 1, 1)
  bt_subtype <- as.character(meta$BT)

  # Keep most variable features
  feature_var <- apply(expr, 1, var)
  keep        <- order(feature_var, decreasing = TRUE)[seq_len(min(n_top_features, nrow(expr)))]
  expr        <- expr[keep, , drop = FALSE]

  # Transpose to samples x features, z-score features
  mat <- t(expr)
  mu  <- colMeans(mat); sd <- apply(mat, 2, sd) + 1e-12
  mat <- sweep(sweep(mat, 2, mu, "-"), 2, sd, "/")

  sample_names  <- rownames(mat)
  feature_names <- colnames(mat)

  metadata <- data.frame(
    sample_id  = sample_names,
    cell_type  = cell_type,
    bt_subtype = bt_subtype,
    row.names  = sample_names,
    stringsAsFactors = FALSE
  )

  cat(sprintf("[OK] ALL dataset loaded: %d samples x %d features  (B=%d, T=%d)\n",
              nrow(mat), ncol(mat),
              sum(cell_type == "B"), sum(cell_type == "T")))

  invisible(list(
    data          = mat,
    sample_names  = sample_names,
    feature_names = feature_names,
    metadata      = metadata
  ))
}
