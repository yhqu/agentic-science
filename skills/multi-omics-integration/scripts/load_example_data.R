# =============================================================================
# Multi-omics integration: data loading
# -----------------------------------------------------------------------------
# Two entry points:
#   load_cll_data() -> list(data, metadata)
#       Loads the bundled CLL multi-omics dataset (200 patients, 4 omics):
#         Drugs (310 features), Methylation (4,248), mRNA (5,000),
#         Mutations (69, binary). Also attempts to fetch clinical metadata
#         from the EBI MOFA tutorial mirror.
#   load_user_data(file_paths, metadata_path = NULL) -> list(data, metadata)
#       Loads CSV/TSV matrices specified by a named list of file paths.
#
# Inputs : optional list of file paths and metadata path; defaults to CLL demo.
# Outputs: list with `data` (named list of matrices, features x samples)
#          and `metadata` (data.frame, or NULL if unavailable).
# Example: source("scripts/load_example_data.R")
#          cll <- load_cll_data()
# =============================================================================

options(repos = c(CRAN = "https://cloud.r-project.org"))


.install_if_missing <- function(pkg, bioc = FALSE) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        cat("Installing", pkg, "...\n")
        if (bioc) {
            if (!requireNamespace("BiocManager", quietly = TRUE)) {
                install.packages("BiocManager")
            }
            BiocManager::install(pkg, ask = FALSE, update = FALSE)
        } else {
            install.packages(pkg)
        }
    }
}


#' Load the CLL multi-omics demonstration dataset
#'
#' @return A list with two components:
#'   * `data` — named list of 4 matrices (Drugs, Methylation, mRNA, Mutations),
#'     each `features x samples`.
#'   * `metadata` — data.frame of sample annotations, or NULL if download fails.
load_cll_data <- function() {
    cat("\n=== Loading CLL multi-omics example data ===\n\n")

    .install_if_missing("MOFAdata", bioc = TRUE)
    library(MOFAdata)

    cat("Loading CLL multi-omics data (200 patients, 4 omics layers)...\n")
    holder <- new.env()
    utils::data("CLL_data", package = "MOFAdata", envir = holder)
    CLL_data <- holder$CLL_data

    stopifnot(is.list(CLL_data), length(CLL_data) >= 4L)
    .summarize_views(CLL_data)

    metadata <- .download_cll_metadata()

    cat("\n✓ Data loaded successfully!\n\n")
    list(data = CLL_data, metadata = metadata)
}


#' Load user-supplied multi-omics matrices and optional metadata
#'
#' @param file_paths Named list of file paths to CSV/TSV matrices. Names become
#'   view names; first column of each file is the feature identifier.
#' @param metadata_path Optional path to a sample metadata CSV/TSV (column
#'   `sample` matches matrix column names).
#' @return list(data = <named list of matrices>, metadata = <data.frame|NULL>).
load_user_data <- function(file_paths, metadata_path = NULL) {
    cat("\n=== Loading user multi-omics data ===\n\n")

    if (!is.list(file_paths) || is.null(names(file_paths))) {
        stop("file_paths must be a named list of file paths (one per view).")
    }
    if (length(file_paths) < 2L) {
        stop("Provide at least 2 views; got ", length(file_paths), ".")
    }

    data_list <- list()
    for (view_name in names(file_paths)) {
        path <- file_paths[[view_name]]
        cat(sprintf("Loading %s from %s ...\n", view_name, basename(path)))
        data_list[[view_name]] <- .read_matrix(path)
        cat(sprintf("  %s: %d features x %d samples\n",
                    view_name,
                    nrow(data_list[[view_name]]),
                    ncol(data_list[[view_name]])))
    }

    metadata <- NULL
    if (!is.null(metadata_path)) {
        cat(sprintf("\nLoading metadata from %s ...\n", basename(metadata_path)))
        metadata <- .read_metadata(metadata_path)
        cat(sprintf("  Metadata: %d samples, %d variables\n",
                    nrow(metadata), ncol(metadata)))
    }

    all_samples <- unique(unlist(lapply(data_list, colnames)))
    cat(sprintf("\n  Total views: %d\n", length(data_list)))
    cat(sprintf("  Total unique samples: %d\n", length(all_samples)))

    cat("\n✓ Data loaded successfully!\n\n")
    list(data = data_list, metadata = metadata)
}


# ---- helpers -----------------------------------------------------------------

.summarize_views <- function(data_list) {
    all_samples <- unique(unlist(lapply(data_list, colnames)))
    cat("\nDataset overview:\n")
    cat(sprintf("  Total unique samples: %d\n", length(all_samples)))
    cat("\n  View summaries:\n")
    for (view_name in names(data_list)) {
        mat <- data_list[[view_name]]
        pct_missing <- round((1 - ncol(mat) / length(all_samples)) * 100, 1)
        cat(sprintf("    %-15s %5d features x %3d samples (%4.1f%% samples missing)\n",
                    view_name, nrow(mat), ncol(mat), pct_missing))
    }
    shared <- Reduce(intersect, lapply(data_list, colnames))
    cat(sprintf("\n  Samples with all %d views: %d / %d (%.0f%%)\n",
                length(data_list),
                length(shared),
                length(all_samples),
                100 * length(shared) / max(1L, length(all_samples))))
}


.read_matrix <- function(path) {
    is_tab <- grepl("\\.(tsv|txt)$", path, ignore.case = TRUE)
    reader <- if (is_tab) utils::read.delim else utils::read.csv
    as.matrix(reader(path, row.names = 1, check.names = FALSE))
}


.read_metadata <- function(path) {
    is_tab <- grepl("\\.(tsv|txt)$", path, ignore.case = TRUE)
    reader <- if (is_tab) utils::read.delim else utils::read.csv
    reader(path, row.names = 1, stringsAsFactors = FALSE)
}


.download_cll_metadata <- function() {
    cat("\nDownloading sample metadata ...\n")
    urls <- c(
        "https://ftp.ebi.ac.uk/pub/databases/mofa/cll_vignette/sample_metadata.txt",
        "https://raw.githubusercontent.com/bioFAM/MOFA2_tutorials/master/R_tutorials/CLL/sample_metadata.txt"
    )

    for (url in urls) {
        meta <- tryCatch({
            tmp <- tempfile(fileext = ".txt")
            options(timeout = 60)
            utils::download.file(url, tmp, quiet = TRUE, method = "auto")
            df <- utils::read.delim(tmp, stringsAsFactors = FALSE)
            unlink(tmp)
            df
        }, error = function(e) {
            cat(sprintf("  (download failed from %s)\n", substr(url, 1, 60)))
            NULL
        })

        if (!is.null(meta) && nrow(meta) > 0L && "sample" %in% colnames(meta)) {
            rownames(meta) <- meta$sample
            cat(sprintf("  Metadata loaded: %d samples, %d variables\n",
                        nrow(meta), ncol(meta)))
            cat(sprintf("  Variables: %s\n", paste(colnames(meta), collapse = ", ")))
            return(meta)
        }
    }

    cat("  Metadata download failed; proceeding without clinical annotations.\n")
    cat("  (Factor-trait association plots will be skipped.)\n")
    NULL
}
