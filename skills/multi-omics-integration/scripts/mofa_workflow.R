# =============================================================================
# Multi-omics integration: MOFA+ training workflow
# -----------------------------------------------------------------------------
# Builds a MOFA object from a named list of matrices, configures the data /
# model / training options, and trains via run_mofa(). Returns the trained
# model with sample metadata attached when provided.
#
# Inputs : named list of matrices (features x samples) and optional metadata.
# Outputs: trained MOFA model (also written as HDF5 in `output_dir`).
# Example: source("scripts/mofa_workflow.R")
#          model <- run_mofa_analysis(cll$data, metadata = cll$metadata,
#                                     n_factors = 15)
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


#' Train a MOFA+ model on a multi-omics dataset
#'
#' @param data_list Named list of matrices, features x samples per view.
#' @param metadata Optional sample annotation data.frame with a `sample` column.
#' @param n_factors Number of latent factors to infer (default 15).
#' @param likelihoods Optional named vector of likelihoods per view; auto-detected
#'   when NULL ("bernoulli" for 0/1 matrices, "gaussian" otherwise).
#' @param convergence_mode One of "fast", "medium", "slow" (default "slow").
#' @param seed Random seed (default 42).
#' @param scale_views Logical; scale views to unit variance (default TRUE).
#' @param output_dir Directory for the MOFA HDF5 file (default "mofa_results").
#' @return A trained MOFA model.
run_mofa_analysis <- function(data_list,
                              metadata         = NULL,
                              n_factors        = 15L,
                              likelihoods      = NULL,
                              convergence_mode = "slow",
                              seed             = 42L,
                              scale_views      = TRUE,
                              output_dir       = "mofa_results") {

    cat("\n=== Running MOFA+ multi-omics factor analysis ===\n\n")

    .install_if_missing("MOFA2", bioc = TRUE)
    library(MOFA2)

    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

    likelihoods <- .resolve_likelihoods(data_list, likelihoods)

    mofa <- .build_mofa_object(data_list)

    mofa <- .configure_options(mofa,
                               likelihoods      = likelihoods,
                               n_factors        = n_factors,
                               convergence_mode = convergence_mode,
                               seed             = seed,
                               scale_views      = scale_views)

    model <- .train(mofa, output_dir)

    if (!is.null(metadata)) {
        model <- .attach_metadata(model, metadata)
    }

    .report_variance(model)

    model@cache[["analysis_params"]] <- list(
        n_factors        = n_factors,
        convergence_mode = convergence_mode,
        seed             = seed,
        scale_views      = scale_views,
        likelihoods      = likelihoods,
        output_dir       = output_dir
    )

    cat("\n✓ MOFA model trained successfully!\n\n")
    model
}


# ---- internals ---------------------------------------------------------------

.resolve_likelihoods <- function(data_list, likelihoods) {
    if (!is.null(likelihoods)) return(likelihoods)
    likelihoods <- vapply(data_list, function(mat) {
        vals <- as.vector(mat[!is.na(mat)])
        if (length(vals) == 0L) return("gaussian")
        if (all(vals %in% c(0, 1))) "bernoulli" else "gaussian"
    }, character(1L))

    cat("Auto-detected likelihoods:\n")
    for (v in names(likelihoods)) {
        cat(sprintf("  %-15s -> %s\n", v, likelihoods[v]))
    }
    cat("\n")
    likelihoods
}


.build_mofa_object <- function(data_list) {
    cat("Creating MOFA object ...\n")
    mofa <- MOFA2::create_mofa(data_list)
    cat(sprintf("  Views: %s\n",
                paste(MOFA2::views_names(mofa), collapse = ", ")))
    cat(sprintf("  Samples: %d\n", sum(mofa@dimensions$N)))
    cat(sprintf("  Features per view: %s\n",
                paste(mofa@dimensions$D, collapse = ", ")))
    mofa
}


.configure_options <- function(mofa,
                                likelihoods,
                                n_factors,
                                convergence_mode,
                                seed,
                                scale_views) {

    cat("\nConfiguring data options ...\n")
    data_opts <- MOFA2::get_default_data_options(mofa)
    data_opts$scale_views <- isTRUE(scale_views)
    cat(sprintf("  scale_views: %s\n", data_opts$scale_views))

    cat("Configuring model options ...\n")
    model_opts <- MOFA2::get_default_model_options(mofa)
    model_opts$num_factors <- n_factors
    model_opts$likelihoods <- likelihoods
    cat(sprintf("  num_factors: %d\n", n_factors))

    cat("Configuring training options ...\n")
    train_opts <- MOFA2::get_default_training_options(mofa)
    train_opts$convergence_mode <- convergence_mode
    train_opts$seed              <- seed
    train_opts$maxiter           <- 1000L
    train_opts$verbose           <- FALSE
    cat(sprintf("  convergence_mode: %s\n", convergence_mode))

    mofa <- MOFA2::prepare_mofa(mofa,
                                data_options     = data_opts,
                                model_options    = model_opts,
                                training_options = train_opts)
    cat(sprintf("  seed: %d\n", seed))
    cat(sprintf("  maxiter: %d\n", train_opts$maxiter))
    mofa
}


.train <- function(mofa, output_dir) {
    outfile <- file.path(output_dir, "mofa_model.hdf5")
    cat("\nTraining MOFA model (typically 2-5 minutes) ...\n")
    cat("  (First run also sets up the basilisk Python env, ~1-3 min extra.)\n\n")
    MOFA2::run_mofa(mofa, outfile = outfile, use_basilisk = TRUE)
}


.attach_metadata <- function(model, metadata) {
    cat("\nAttaching sample metadata ...\n")
    tryCatch({
        model_samples <- unlist(MOFA2::samples_names(model))
        common <- intersect(model_samples, rownames(metadata))
        if (length(common) == 0L) {
            cat("  Warning: no overlap between metadata rownames and model samples.\n")
            return(model)
        }
        aligned <- metadata[common, , drop = FALSE]
        aligned$sample <- common
        aligned$group  <- "group1"
        MOFA2::samples_metadata(model) <- aligned
        cat(sprintf("  Metadata attached for %d / %d samples\n",
                    length(common), length(model_samples)))
    }, error = function(e) {
        cat(sprintf("  Warning: could not attach metadata: %s\n",
                    conditionMessage(e)))
    })
    model
}


.report_variance <- function(model) {
    cat("\n--- Variance explained ---\n")
    r2          <- MOFA2::get_variance_explained(model)
    r2_per_fac  <- r2$r2_per_factor[[1L]]
    r2_total    <- r2$r2_total[[1L]]

    cat("\nTotal variance explained per view:\n")
    for (v in names(r2_total)) {
        cat(sprintf("  %-15s %5.1f%%\n", v, r2_total[v]))
    }

    n_active <- sum(apply(r2_per_fac, 1, max) > 1)
    cat(sprintf("\nActive factors (max R%% > 1 in any view): %d / %d\n",
                n_active, nrow(r2_per_fac)))
}
