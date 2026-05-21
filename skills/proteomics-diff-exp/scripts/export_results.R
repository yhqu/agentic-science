# export_results.R
# Serialize the limma+DEqMS pipeline outputs to disk: CSVs, RDS analysis object,
# markdown report (always) and PDF report (when rmarkdown+LaTeX are available).
#
# Entry point: export_all(fit_deqms, deqms_results, protein_matrix, metadata, ...)

#' Export every downstream artefact from a proteomics DE run
#'
#' @param fit_deqms        DEqMS fit object (from basic_workflow.R)
#' @param deqms_results    Results data.frame (from basic_workflow.R)
#' @param protein_matrix   Log2 normalized intensity matrix
#' @param metadata         Sample metadata data.frame
#' @param psm_counts       Optional named numeric vector of PSM counts
#' @param comparison_name  Contrast label; inferred from caller if NULL
#' @param output_dir       Destination directory (created if missing)
#' @param padj_threshold   Adjusted p-value cutoff for significant_results.csv
#' @param lfc_threshold    |log2FC| cutoff for significant_results.csv
#' @export
export_all <- function(fit_deqms, deqms_results, protein_matrix, metadata,
                       psm_counts = NULL, comparison_name = NULL,
                       output_dir = "results",
                       padj_threshold = 0.05, lfc_threshold = 0.58) {

    cat("\n=== Exporting proteomics DE results ===\n\n")

    if (!dir.exists(output_dir)) {
        dir.create(output_dir, recursive = TRUE)
        cat(sprintf("Created %s\n\n", output_dir))
    }

    if (is.null(comparison_name) &&
        exists("comparison_name", envir = parent.frame())) {
        comparison_name <- get("comparison_name", envir = parent.frame())
    }
    if (is.null(comparison_name)) comparison_name <- "comparison"

    if (is.null(psm_counts) && !is.null(fit_deqms$count)) {
        psm_counts <- fit_deqms$count
    }

    # 1. all results
    cat("1. all_results.csv\n")
    write.csv(deqms_results,
              file.path(output_dir, "all_results.csv"), row.names = FALSE)
    cat(sprintf("   %d proteins written\n\n", nrow(deqms_results)))

    # 2. significant subset
    cat("2. significant_results.csv\n")
    sig <- deqms_results[!is.na(deqms_results$sca.adj.pval) &
                             deqms_results$sca.adj.pval < padj_threshold &
                             abs(deqms_results$logFC) > lfc_threshold, ]
    sig <- sig[order(sig$sca.adj.pval), ]
    write.csv(sig,
              file.path(output_dir, "significant_results.csv"), row.names = FALSE)
    cat(sprintf("   %d significant (%d up, %d down) at q < %g, |logFC| > %g\n\n",
                nrow(sig), sum(sig$logFC > 0), sum(sig$logFC < 0),
                padj_threshold, lfc_threshold))

    # 3. normalized matrix
    cat("3. normalized_protein_matrix.csv\n")
    write.csv(protein_matrix,
              file.path(output_dir, "normalized_protein_matrix.csv"), row.names = TRUE)
    cat(sprintf("   %d x %d (proteins x samples)\n\n",
                nrow(protein_matrix), ncol(protein_matrix)))

    # 4. RDS analysis object
    cat("4. analysis_object.rds\n")
    analysis_object <- list(
        fit_deqms       = fit_deqms,
        deqms_results   = deqms_results,
        protein_matrix  = protein_matrix,
        metadata        = metadata,
        psm_counts      = psm_counts,
        comparison_name = comparison_name,
        thresholds      = list(padj = padj_threshold, lfc = lfc_threshold)
    )
    saveRDS(analysis_object, file.path(output_dir, "analysis_object.rds"))
    cat("   readRDS('results/analysis_object.rds') unpacks the full result.\n\n")

    # 5. PSM counts
    if (!is.null(psm_counts)) {
        cat("5. psm_counts.csv\n")
        psm_df <- data.frame(
            protein   = names(psm_counts),
            psm_count = as.integer(psm_counts)
        )
        psm_df <- psm_df[order(psm_df$psm_count, decreasing = TRUE), ]
        write.csv(psm_df,
                  file.path(output_dir, "psm_counts.csv"), row.names = FALSE)
        cat(sprintf("   %d proteins written\n\n", nrow(psm_df)))
    }

    # 6. top 100
    cat("6. top100_proteins.csv\n")
    top100 <- head(deqms_results[order(deqms_results$sca.adj.pval), ], 100)
    write.csv(top100,
              file.path(output_dir, "top100_proteins.csv"), row.names = FALSE)
    cat("   100 proteins written\n\n")

    # 7. markdown report
    cat("7. analysis_report.md\n")
    .write_md_report(deqms_results, metadata, comparison_name,
                     output_dir, padj_threshold, lfc_threshold)
    cat("   markdown ready\n\n")

    # 8. PDF report (best-effort)
    cat("8. analysis_report.pdf\n")
    tryCatch({
        if (file.exists("scripts/generate_report.R")) {
            source("scripts/generate_report.R")
        } else {
            source(file.path(getwd(), "scripts", "generate_report.R"))
        }
        pdf_path <- generate_report(deqms_results, metadata,
                                    comparison_name = comparison_name,
                                    output_dir = output_dir,
                                    padj_threshold = padj_threshold,
                                    lfc_threshold = lfc_threshold)
        if (!is.null(pdf_path)) cat("   PDF written\n\n") else cat("   skipped\n\n")
    }, error = function(e) {
        cat(sprintf("   PDF generation skipped: %s\n", conditionMessage(e)))
        cat("   Markdown report still available\n\n")
    })

    cat("\n=== Export Complete ===\n")
    cat(sprintf("Files in %s:\n", output_dir))
    for (f in list.files(output_dir, pattern = "\\.(csv|rds|md|pdf)$")) {
        cat(sprintf("  - %s\n", f))
    }
    cat("\n")
    invisible(output_dir)
}

.write_md_report <- function(deqms_results, metadata,
                             comparison_name, output_dir,
                             padj_threshold, lfc_threshold) {
    n_total <- nrow(deqms_results)
    sig <- deqms_results[!is.na(deqms_results$sca.adj.pval) &
                             deqms_results$sca.adj.pval < padj_threshold &
                             abs(deqms_results$logFC) > lfc_threshold, ]
    n_sig  <- nrow(sig)
    n_up   <- sum(sig$logFC > 0)
    n_down <- sum(sig$logFC < 0)
    top10  <- head(deqms_results[order(deqms_results$sca.adj.pval), ], 10)

    lines <- c(
        "# Proteomics Differential Expression Report",
        "",
        sprintf("**Date:** %s", format(Sys.Date(), "%B %d, %Y")),
        sprintf("**Comparison:** %s", comparison_name),
        "",
        "## Summary",
        "",
        sprintf("- Proteins tested: %s", format(n_total, big.mark = ",")),
        sprintf("- Significant: %d", n_sig),
        sprintf("  - Upregulated: %d", n_up),
        sprintf("  - Downregulated: %d", n_down),
        sprintf("- Samples: %d", nrow(metadata)),
        sprintf("- Conditions: %s", paste(levels(metadata$condition), collapse = ", ")),
        "",
        "## Methods",
        "",
        "Pipeline (limma + DEqMS):",
        "1. PSM-to-protein aggregation via DEqMS::medianSweeping.",
        "2. Missingness filter (drop proteins with >50% NA in every condition).",
        "3. MinProb (default) or kNN imputation of remaining NAs.",
        "4. Median centering normalization (column median subtracted).",
        "5. limma::lmFit -> limma::contrasts.fit -> limma::eBayes.",
        "6. DEqMS::spectraCounteBayes — PSM-count-aware variance moderation.",
        "",
        "## Top 10 differentially expressed proteins",
        "",
        "| Protein | logFC | DEqMS q | limma q | PSMs |",
        "|---------|-------|---------|---------|------|"
    )
    for (i in seq_len(nrow(top10))) {
        lines <- c(lines, sprintf("| %s | %.3f | %.2e | %.2e | %d |",
            top10$protein[i], top10$logFC[i],
            top10$sca.adj.pval[i], top10$adj.P.Val[i],
            top10$count[i]))
    }
    lines <- c(lines, "",
        "## References",
        "",
        "1. Zhu Y, et al. DEqMS. Mol Cell Proteomics. 2020;19(6):1047-1057.",
        "2. Ritchie ME, et al. limma. Nucleic Acids Res. 2015;43(7):e47.",
        "")
    writeLines(lines, file.path(output_dir, "analysis_report.md"))
}
