# ============================================================================
# Two-sample MR — export tabular results, RDS object, and PDF report
# ----------------------------------------------------------------------------
# Public function:
#   export_all(mr_results, sensitivity_results, dat, output_dir = "mr_results")
# ============================================================================

#' Export every analysis artefact to disk.
#'
#' Files produced:
#'   mr_results.csv              Primary MR estimates per method
#'   heterogeneity_results.csv   Cochran's Q
#'   pleiotropy_results.csv      MR-Egger intercept
#'   directionality_results.csv  Steiger test (if available)
#'   harmonized_data.csv         SNP-level harmonised data
#'   single_snp_results.csv      Per-SNP Wald ratios
#'   leaveoneout_results.csv     Leave-one-out estimates
#'   mr_object.rds               Complete analysis object
#'   mr_report.pdf               Structured analysis report (auto-generated)
#'
#' @param mr_results          Output of run_mr().
#' @param sensitivity_results Output of run_sensitivity().
#' @param dat                 Harmonised data frame from load_data.R.
#' @param output_dir          Output directory (default "mr_results").
export_all <- function(mr_results, sensitivity_results, dat,
                       output_dir = "mr_results") {
    cat("\n=== Exporting MR results ===\n\n")
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

    files_saved <- 0L

    files_saved <- files_saved + .write_csv(
        mr_results,
        file.path(output_dir, "mr_results.csv"),
        "primary MR estimates"
    )

    files_saved <- files_saved + .write_csv(
        sensitivity_results$heterogeneity,
        file.path(output_dir, "heterogeneity_results.csv"),
        "Cochran's Q"
    )

    files_saved <- files_saved + .write_csv(
        sensitivity_results$pleiotropy,
        file.path(output_dir, "pleiotropy_results.csv"),
        "MR-Egger intercept"
    )

    if (!is.null(sensitivity_results$directionality)) {
        files_saved <- files_saved + .write_csv(
            sensitivity_results$directionality,
            file.path(output_dir, "directionality_results.csv"),
            "Steiger directionality"
        )
    } else {
        cat("  directionality: skipped (Steiger test unavailable)\n")
    }

    files_saved <- files_saved + .write_csv(
        dat,
        file.path(output_dir, "harmonized_data.csv"),
        "SNP-level harmonised data"
    )

    files_saved <- files_saved + .write_csv(
        sensitivity_results$singlesnp,
        file.path(output_dir, "single_snp_results.csv"),
        "single-SNP Wald ratios"
    )

    files_saved <- files_saved + .write_csv(
        sensitivity_results$leaveoneout,
        file.path(output_dir, "leaveoneout_results.csv"),
        "leave-one-out"
    )

    # ---- RDS analysis object ----
    cat("  analysis object (RDS)...\n")
    rds_path <- file.path(output_dir, "mr_object.rds")
    saveRDS(.build_rds_payload(mr_results, sensitivity_results, dat),
            rds_path)
    cat("    -> ", rds_path, "\n", sep = "")
    cat("    load with: mr_obj <- readRDS('", rds_path, "')\n", sep = "")
    files_saved <- files_saved + 1L

    # ---- PDF report ----
    cat("  analysis report (PDF)...\n")
    tryCatch({
        source("scripts/generate_report.R", local = FALSE)
        generate_report(mr_results, sensitivity_results, dat, output_dir)
        files_saved <- files_saved + 1L
    }, error = function(e) {
        cat("    report generation failed: ",
            conditionMessage(e), "\n", sep = "")
        cat("    all other artefacts saved successfully.\n")
    })

    cat("\n  files written to: ", output_dir, "/\n", sep = "")
    cat("  total files     : ", files_saved, "\n",  sep = "")
    cat("\n=== Export Complete ===\n")
    invisible(files_saved)
}

# --- internal helpers -------------------------------------------------------

.write_csv <- function(x, path, label) {
    cat("  ", label, "...\n", sep = "")
    utils::write.csv(x, path, row.names = FALSE)
    cat("    -> ", path, "\n", sep = "")
    1L
}

.build_rds_payload <- function(mr_results, sensitivity_results, dat) {
    list(
        mr_results      = mr_results,
        sensitivity     = sensitivity_results,
        harmonized_data = dat,
        metadata = list(
            date                = Sys.time(),
            exposure            = unique(dat$exposure)[1],
            outcome             = unique(dat$outcome)[1],
            n_instruments       = nrow(dat),
            methods             = mr_results$method,
            r_version           = R.version.string,
            twosamplemr_version = as.character(
                utils::packageVersion("TwoSampleMR"))
        )
    )
}
