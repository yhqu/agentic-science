#' Load example WGCNA dataset (female mouse liver, ~135 samples)
#'
#' Downloads the tutorial dataset from the WGCNA project page (Horvath lab),
#' transposes it into samples × genes orientation, joins it to clinical traits,
#' and returns a list ready to drop into the workflow.
#'
#' Dataset: 135 female mouse liver samples, ~3,600 genes (microarray),
#'          clinical traits including weight, glucose, insulin, lipids.
#'
#' @return list with elements `datExpr`, `meta`, and `description`

load_example_wgcna_data <- function() {
  if (length(getOption("repos")) == 0 ||
      identical(getOption("repos")[["CRAN"]], "@CRAN@")) {
    options(repos = c(CRAN = "https://cloud.r-project.org"))
  }
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  if (!requireNamespace("WGCNA", quietly = TRUE)) {
    message("Installing WGCNA (~5 min)…")
    BiocManager::install("WGCNA", update = FALSE, ask = FALSE)
  }
  library(WGCNA)

  expr_url <- "https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/Tutorials/FemaleLiver-Data/LiverFemale3600.csv"
  trait_url <- "https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/Tutorials/FemaleLiver-Data/ClinicalTraits.csv"

  td <- tempdir()
  expr_f  <- file.path(td, "LiverFemale3600.csv")
  trait_f <- file.path(td, "ClinicalTraits.csv")

  message("Downloading female mouse liver dataset (~2 MB)…")
  download.file(expr_url,  expr_f,  method = "auto", quiet = FALSE)
  download.file(trait_url, trait_f, method = "auto", quiet = FALSE)

  message("Loading and transposing expression data…")
  fem <- read.csv(expr_f)
  datExpr <- as.data.frame(t(fem[, -1]))
  colnames(datExpr) <- fem[, 1]
  rownames(datExpr) <- names(fem)[-1]

  gsg <- goodSamplesGenes(datExpr, verbose = 1)
  if (!gsg$allOK) {
    if (sum(!gsg$goodGenes) > 0)
      message("dropping ", sum(!gsg$goodGenes), " genes")
    if (sum(!gsg$goodSamples) > 0)
      message("dropping ", sum(!gsg$goodSamples), " samples")
    datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
  }

  message("Loading and joining clinical traits…")
  traits <- read.csv(trait_f)
  # Drop bookkeeping columns; keep numeric phenotypes
  traits_sub <- traits[, -c(31, 16)]
  traits_sub <- traits_sub[, c(2, 11:36)]
  rows <- match(rownames(datExpr), traits_sub$Mice)
  meta <- traits_sub[rows, -1]
  rownames(meta) <- traits_sub$Mice[rows]

  common <- intersect(rownames(datExpr), rownames(meta))
  datExpr <- datExpr[common, ]
  meta    <- meta[common, ]

  message("✓ Successfully loaded female mouse liver dataset")
  message(sprintf("  %d samples × %d genes, %d traits",
                  nrow(datExpr), ncol(datExpr), ncol(meta)))

  list(
    datExpr = datExpr,
    meta = meta,
    description = sprintf(
      "Female mouse liver dataset (Horvath lab WGCNA tutorial). %d samples × %d genes, %d clinical traits including weight, glucose, insulin, lipids.",
      nrow(datExpr), ncol(datExpr), ncol(meta)
    )
  )
}

#' Validate user-provided data for WGCNA
#'
#' Catches the most common input problems early: orientation, sample size,
#' missing values. Returns a list with an optionally transposed matrix and
#' validation flags.
validate_input_data <- function(expr_data, meta_data = NULL, min_samples = 15) {
  if (!is.data.frame(expr_data) && !is.matrix(expr_data))
    stop("expr_data must be a data.frame or matrix")

  # If clearly genes × samples, transpose
  if (nrow(expr_data) > ncol(expr_data)) {
    message("Detected genes × samples — transposing to samples × genes")
    expr_data <- t(expr_data)
  }

  n_samples <- nrow(expr_data)
  n_genes   <- ncol(expr_data)
  message(sprintf("samples=%d genes=%d", n_samples, n_genes))

  if (n_samples < min_samples)
    stop(sprintf("WGCNA needs ≥%d samples; only %d provided", min_samples, n_samples))
  if (n_samples < 20)
    warning(sprintf("Sample size is small (n=%d). 20+ is recommended for robust modules", n_samples))

  na_frac <- mean(is.na(expr_data))
  if (na_frac > 0.05) warning(sprintf("Missing-value fraction %.1f%% — consider imputation", 100 * na_frac))

  if (!is.null(meta_data)) {
    common <- intersect(rownames(expr_data), rownames(meta_data))
    if (length(common) < n_samples)
      message(sprintf("Joining: %d of %d samples have metadata", length(common), n_samples))
    if (length(common) < min_samples)
      stop("After joining metadata, too few samples remain")
    expr_data <- expr_data[common, ]
    meta_data <- meta_data[common, , drop = FALSE]
  }

  list(datExpr = as.data.frame(expr_data), meta = meta_data,
       ok = TRUE)
}
