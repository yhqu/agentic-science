# load_example_data.R
# Fetch the bundled demo proteomics dataset and validate user-supplied tables.
#
# Demo source: DEqMS ExperimentHub record EH1663 — A431 human epidermoid
# carcinoma cells treated with three miRNAs (miR-191, miR-372, miR-519)
# quantified by TMT 10-plex (PXD004163, Zhu et al., 2020).
#
# Exposes:
#   load_example_data()       — returns list(psm_data, metadata, description)
#   validate_input_data(...)  — sanity-checks user proteomics tables

#' Load the TMT 10-plex A431 miRNA proteomics demo dataset
#'
#' Fetches the PSM-level table from Bioconductor ExperimentHub on first call
#' (cached locally thereafter). Installs missing dependencies if needed.
#'
#' @return A named list:
#'   * psm_data — PSM-level data.frame with a `gene` column and 10 TMT channels
#'   * metadata — sample metadata (sample, condition) with row.names matching TMT channels
#'   * description — short text describing the dataset and accession
#' @examples
#'   data <- load_example_data()
#'   head(data$psm_data)
#'   print(data$metadata)
#' @export
load_example_data <- function() {

    if (length(getOption("repos")) == 0 ||
        identical(unname(getOption("repos")["CRAN"]), "@CRAN@")) {
        options(repos = c(CRAN = "https://cloud.r-project.org"))
    }

    .ensure_pkg <- function(pkg, bioc = FALSE) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            if (bioc) {
                if (!requireNamespace("BiocManager", quietly = TRUE)) {
                    install.packages("BiocManager")
                }
                BiocManager::install(pkg, update = FALSE, ask = FALSE)
            } else {
                install.packages(pkg)
            }
        }
    }

    .ensure_pkg("BiocManager")
    .ensure_pkg("ExperimentHub", bioc = TRUE)
    .ensure_pkg("DEqMS", bioc = TRUE)

    requireNamespace("ExperimentHub", quietly = TRUE)
    requireNamespace("DEqMS", quietly = TRUE)

    cat("Fetching TMT 10-plex proteomics PSM table from ExperimentHub...\n")
    prev_timeout <- getOption("timeout")
    on.exit(options(timeout = prev_timeout), add = TRUE)
    options(timeout = max(prev_timeout, 600))

    eh <- ExperimentHub::ExperimentHub()
    psm_data <- eh[["EH1663"]]

    sample_cols <- colnames(psm_data)[3:12]
    conditions <- c("ctrl", "miR191", "miR372", "miR519",
                    "ctrl", "miR372", "miR519",
                    "ctrl", "miR191", "miR372")
    metadata <- data.frame(
        sample    = sample_cols,
        condition = factor(conditions, levels = c("ctrl", "miR191", "miR372", "miR519")),
        row.names = sample_cols,
        stringsAsFactors = FALSE
    )

    stopifnot(ncol(psm_data) >= 12L,
              all(sample_cols %in% colnames(psm_data)),
              "gene" %in% colnames(psm_data))

    cat(sprintf("\nokay Example data loaded successfully\n"))
    cat(sprintf("  PSMs:       %d\n", nrow(psm_data)))
    cat(sprintf("  Proteins:   %d\n", length(unique(psm_data$gene))))
    cat(sprintf("  Samples:    %d (TMT 10-plex)\n", length(sample_cols)))
    cat(sprintf("  Conditions: %s\n",
                paste(levels(metadata$condition), collapse = ", ")))
    cat("  Replicates per condition:\n")
    print(table(metadata$condition))
    cat("\n")

    invisible(list(
        psm_data    = psm_data,
        metadata    = metadata,
        description = "A431 cells treated with miRNAs (TMT 10-plex, PXD004163)"
    ))
}


#' Validate a user-supplied protein intensity matrix and metadata
#'
#' Coerces to a matrix, drops all-NA rows, aligns the metadata to the columns,
#' ensures `condition` is a factor, and reports replicate counts.
#'
#' @param intensity_matrix Numeric matrix or data.frame (proteins x samples)
#' @param metadata Sample metadata; row.names should match colnames(intensity_matrix)
#' @param psm_counts Optional named numeric vector of PSM counts per protein
#' @param condition_col Metadata column to use as the experimental factor
#' @return Named list (intensity_matrix, metadata, psm_counts) with cleaned objects
#' @export
validate_input_data <- function(intensity_matrix,
                                metadata,
                                psm_counts = NULL,
                                condition_col = "condition") {

    cat("Validating input data...\n")

    if (!is.matrix(intensity_matrix) && !is.data.frame(intensity_matrix)) {
        stop("intensity_matrix must be a matrix or data.frame")
    }
    intensity_matrix <- as.matrix(intensity_matrix)
    if (!is.numeric(intensity_matrix)) {
        stop("intensity_matrix must contain numeric values")
    }

    if (!is.data.frame(metadata)) {
        stop("metadata must be a data.frame")
    }
    if (!condition_col %in% colnames(metadata)) {
        stop(sprintf("metadata is missing the '%s' column. Available: %s",
                     condition_col, paste(colnames(metadata), collapse = ", ")))
    }

    if (!is.null(rownames(metadata)) &&
        all(colnames(intensity_matrix) %in% rownames(metadata))) {
        metadata <- metadata[colnames(intensity_matrix), , drop = FALSE]
    } else if (nrow(metadata) != ncol(intensity_matrix)) {
        stop(sprintf("metadata has %d rows but intensity_matrix has %d columns",
                     nrow(metadata), ncol(intensity_matrix)))
    } else {
        warning("Could not align metadata by row.names; assuming column order matches.")
    }

    drop_rows <- rowSums(!is.na(intensity_matrix)) == 0L
    if (any(drop_rows)) {
        cat(sprintf("  Dropping %d all-NA proteins\n", sum(drop_rows)))
        intensity_matrix <- intensity_matrix[!drop_rows, , drop = FALSE]
    }

    if (!is.factor(metadata[[condition_col]])) {
        metadata[[condition_col]] <- factor(metadata[[condition_col]])
    }
    repl <- table(metadata[[condition_col]])
    if (any(repl < 2L)) {
        warning(sprintf("Conditions with <2 replicates: %s",
                        paste(names(repl[repl < 2L]), collapse = ", ")))
    }

    if (!is.null(psm_counts)) {
        if (!is.numeric(psm_counts)) {
            stop("psm_counts must be a numeric vector")
        }
        if (!is.null(names(psm_counts))) {
            overlap <- length(intersect(rownames(intensity_matrix), names(psm_counts)))
            if (overlap < 0.5 * nrow(intensity_matrix)) {
                warning(sprintf(
                    "Only %d / %d proteins have PSM counts — check ID conventions.",
                    overlap, nrow(intensity_matrix)))
            }
        }
    }

    cat("okay Input validated\n")
    cat(sprintf("  Proteins:   %d\n", nrow(intensity_matrix)))
    cat(sprintf("  Samples:    %d\n", ncol(intensity_matrix)))
    cat(sprintf("  Conditions: %s\n",
                paste(levels(metadata[[condition_col]]), collapse = ", ")))
    if (!is.null(psm_counts)) {
        cat(sprintf("  PSM counts: provided for %d proteins\n", length(psm_counts)))
    }
    cat("\n")

    invisible(list(
        intensity_matrix = intensity_matrix,
        metadata         = metadata,
        psm_counts       = psm_counts
    ))
}
