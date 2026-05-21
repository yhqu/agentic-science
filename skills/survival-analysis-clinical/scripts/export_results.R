# export_results.R
# Serialize the survival pipeline outputs: CSVs, RDS analysis object,
# markdown report. Entry point: export_all(result, output_dir = "results").

export_all <- function(result, output_dir = "results") {
    cat("\n=== Exporting survival analysis results ===\n\n")
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

    # 1. Cox coefficients (drop reference-level NA rows for clean CSV)
    cat("1. cox_coefficients.csv\n")
    coef_out <- result$cox$coefficients
    coef_out <- coef_out[!is.na(coef_out$pval), ]
    write.csv(coef_out, file.path(output_dir, "cox_coefficients.csv"),
              row.names = FALSE)
    cat(sprintf("   %d rows written\n\n", nrow(coef_out)))

    # 2. Patient risk scores
    cat("2. risk_scores.csv\n")
    scores_df <- data.frame(
        sample_id  = result$clinical$sample_id,
        risk_score = result$cox$risk_scores,
        risk_group = result$clinical[[result$risk_col]],
        stringsAsFactors = FALSE
    )
    write.csv(scores_df, file.path(output_dir, "risk_scores.csv"),
              row.names = FALSE)
    cat(sprintf("   %d patients written\n\n", nrow(scores_df)))

    # 3. Clinical table with appended risk group
    cat("3. clinical_annotated.csv\n")
    write.csv(result$clinical,
              file.path(output_dir, "clinical_annotated.csv"),
              row.names = FALSE)
    cat(sprintf("   %d rows written\n\n", nrow(result$clinical)))

    # 4. Per-group survival summary
    cat("4. survival_summary.csv\n")
    summary_df <- .summary_table(result)
    write.csv(summary_df, file.path(output_dir, "survival_summary.csv"),
              row.names = FALSE)
    cat(sprintf("   %d groups summarized\n\n", nrow(summary_df)))

    # 5. PH (Schoenfeld) test
    cat("5. ph_assumption_test.csv\n")
    ph_df <- data.frame(
        variable = rownames(result$ph_test$table),
        chisq    = result$ph_test$table[, "chisq"],
        df       = result$ph_test$table[, "df"],
        p        = result$ph_test$table[, "p"],
        stringsAsFactors = FALSE, row.names = NULL
    )
    write.csv(ph_df, file.path(output_dir, "ph_assumption_test.csv"),
              row.names = FALSE)
    cat(sprintf("   %d rows written\n\n", nrow(ph_df)))

    # 6. RDS analysis object
    cat("6. survival_model.rds\n")
    saveRDS(result, file.path(output_dir, "survival_model.rds"))
    cat("   readRDS('results/survival_model.rds') reloads the full model\n\n")

    # 7. Markdown report
    cat("7. survival_report.md\n")
    writeLines(.markdown_report(result),
               file.path(output_dir, "survival_report.md"))
    cat("   markdown ready\n\n")

    cat("\n=== Export Complete ===\n")
    cat(sprintf("\nFiles in %s:\n", output_dir))
    for (f in list.files(output_dir, recursive = FALSE)) {
        size <- file.info(file.path(output_dir, f))$size
        cat(sprintf("  %s (%s)\n", f, .pretty_size(size)))
    }
    invisible(output_dir)
}

# -------- helpers --------

.summary_table <- function(result) {
    clinical  <- result$clinical
    risk_col  <- result$risk_col
    time_col  <- result$time_col
    event_col <- result$event_col

    groups <- unique(clinical[[risk_col]])
    groups <- groups[!is.na(groups)]

    rows <- lapply(groups, function(g) {
        subset <- clinical[clinical[[risk_col]] == g &
                               !is.na(clinical[[risk_col]]), ]
        f <- as.formula(sprintf("Surv(%s, %s) ~ 1", time_col, event_col))
        fit <- survival::survfit(f, data = subset)
        tbl <- summary(fit)$table
        median_surv <- tbl["median"]
        lcl <- tbl["0.95LCL"]
        ucl <- tbl["0.95UCL"]
        reliable <- !is.na(ucl)

        data.frame(
            group           = g,
            n               = nrow(subset),
            events          = sum(subset[[event_col]], na.rm = TRUE),
            event_rate      = round(mean(subset[[event_col]], na.rm = TRUE), 3),
            median_survival = if (reliable) round(median_surv, 2) else NA_real_,
            median_lower_ci = round(lcl, 2),
            median_upper_ci = round(ucl, 2),
            median_reliable = reliable,
            stringsAsFactors = FALSE
        )
    })
    do.call(rbind, rows)
}

.coalesce <- function(x, default) if (is.null(x)) default else x

.markdown_report <- function(result) {
    ctx <- result$report_context
    coef <- result$cox$coefficients
    coef <- coef[!is.na(coef$pval), ]
    reliable <- isTRUE(result$median_reliable)

    lines <- c(
        sprintf("# %s — Survival Analysis Report", result$dataset_name),
        "",
        sprintf("**Date:** %s", Sys.Date()),
        sprintf("**Samples:** %d", result$n_total),
        sprintf("**Events:** %d (%.1f%%)",
                result$n_events,
                100 * result$n_events / result$n_total),
        sprintf("**c-index:** %.3f", result$concordance),
        if (reliable)
            sprintf("**Median survival:** %.2f years", result$median_survival)
        else
            "**Median survival:** Not reached (KM curve does not cross 50%)",
        if (!is.null(result$median_followup) && !is.na(result$median_followup))
            sprintf("**Median follow-up (reverse KM):** %.2f years",
                    result$median_followup)
        else NULL,
        if (!is.null(result$epv))
            sprintf("**Events per variable (EPV):** %.1f %s",
                    result$epv,
                    if (result$epv < 10) "**(low — model may be overfitted)**" else "(adequate)")
        else NULL,
        if (!is.null(result$n_excluded) && result$n_excluded > 0L)
            sprintf("**Excluded from Cox model:** %d (%.1f%%) due to missing covariates",
                    result$n_excluded,
                    100 * result$n_excluded / result$n_total)
        else NULL,
        ""
    )

    if (!is.null(result$landmark_survival)) {
        ls <- result$landmark_survival
        lines <- c(lines,
                   "### Landmark survival rates",
                   "",
                   "| Timepoint | Survival | 95% CI | N at risk |",
                   "|-----------|----------|--------|-----------|")
        for (i in seq_len(nrow(ls))) {
            lines <- c(lines, sprintf("| %g-year | %.1f%% | %.1f%%-%.1f%% | %d |",
                                      ls$time[i], 100 * ls$survival[i],
                                      100 * ls$lower_ci[i],
                                      100 * ls$upper_ci[i],
                                      ls$n_risk[i]))
        }
        lines <- c(lines, "")
    }

    lines <- c(lines,
        "## Methods",
        "",
        sprintf("- **Disease:** %s",
                .coalesce(ctx$disease, "Not specified")),
        sprintf("- **Data source:** %s",
                .coalesce(ctx$source, "Not specified")),
        sprintf("- **Endpoint:** %s",
                .coalesce(ctx$endpoints, "Overall survival")),
        sprintf("- **Cox covariates:** %s",
                paste(names(coef(result$cox$model)), collapse = ", ")),
        sprintf("- **Risk stratification:** %s split",
                result$risk_strata_method)
    )

    if (length(result$dropped_covariates) > 0L) {
        lines <- c(lines,
                   sprintf("- **Dropped covariates:** %s",
                           paste(names(result$dropped_covariates),
                                 collapse = ", ")))
        for (nm in names(result$dropped_covariates)) {
            lines <- c(lines,
                       sprintf("  - %s: %s", nm, result$dropped_covariates[[nm]]))
        }
    }

    if (length(result$reference_levels) > 0L) {
        ref_strs <- vapply(names(result$reference_levels), function(nm) {
            rl <- result$reference_levels[[nm]]
            sprintf("%s = %s (N=%d)", nm, rl$reference, rl$n)
        }, character(1))
        lines <- c(lines, sprintf("- **Reference groups:** %s",
                                  paste(ref_strs, collapse = "; ")))
    }

    if (!is.null(result$diagnostics$missing_assessment)) {
        informative <- Filter(function(x) isTRUE(x$informative),
                              result$diagnostics$missing_assessment)
        if (length(informative) > 0L) {
            lines <- c(lines, "- **Informative missingness detected:**")
            for (nm in names(informative)) {
                ma <- informative[[nm]]
                lines <- c(lines, sprintf(
                    "  - %s: %d missing (%.1f%%), event rate %.1f%% (missing) vs %.1f%% (non-missing), Fisher p=%s",
                    nm, ma$n_missing, ma$pct_missing,
                    100 * ma$event_rate_missing,
                    100 * ma$event_rate_nonmissing,
                    format.pval(ma$fisher_p, digits = 3)))
            }
        }
    }

    if (isTRUE(result$diagnostics$followup_anomaly)) {
        lines <- c(lines, sprintf(
            "- **Follow-up anomaly:** median follow-up (%.2f yr) very short vs max obs (%.1f yr). Investigate before interpreting.",
            result$median_followup, result$diagnostics$max_obs_time))
    }

    lines <- c(lines, "",
        "## Cox proportional hazards results",
        "",
        "| Variable | HR | 95% CI | p |",
        "|----------|---:|-------:|--:|")
    for (i in seq_len(nrow(coef))) {
        lines <- c(lines, sprintf("| %s | %.2f | %.2f-%.2f | %s |",
                                  coef$variable[i],
                                  coef$hazard_ratio[i],
                                  coef$hr_lower[i],
                                  coef$hr_upper[i],
                                  format.pval(coef$pval[i], digits = 3)))
    }

    lines <- c(lines, "",
        "## Proportional hazards assumption",
        "")
    global_p <- result$ph_test$table["GLOBAL", "p"]
    if (global_p < 0.05) {
        lines <- c(lines,
            sprintf("**WARNING:** global PH test p = %s — assumption may be violated.",
                    format.pval(global_p, digits = 3)),
            "Consider time-varying coefficients or a stratified Cox model.")
    } else {
        lines <- c(lines,
            sprintf("PH assumption satisfied (global p = %s)",
                    format.pval(global_p, digits = 3)))
    }

    lines <- c(lines, "",
        "## Generated files",
        "",
        "| File | Description |",
        "|------|-------------|",
        "| cox_coefficients.csv | HRs with CIs and p-values |",
        "| risk_scores.csv | Patient risk scores and group assignments |",
        "| clinical_annotated.csv | Clinical table with risk groups |",
        "| survival_summary.csv | Per-group summary statistics |",
        "| ph_assumption_test.csv | Schoenfeld residual test results |",
        "| survival_model.rds | Complete analysis object for downstream use |",
        "| km_overall.png/svg | Overall Kaplan-Meier curve |",
        "| km_stratified.png/svg | Stratified Kaplan-Meier curves |",
        "| forest_plot.png/svg | Hazard ratio forest plot |",
        "| km_risk_groups.png/svg | Risk-group Kaplan-Meier curves |",
        "| schoenfeld_diagnostics.png/svg | PH assumption diagnostic plots |",
        "| cumulative_hazard.png/svg | Cumulative hazard curve |",
        "",
        "## Citation",
        "",
        sprintf("- **Data:** %s",
                .coalesce(ctx$citation, "User-provided")),
        "- **Methods:** Cox PH (survival), KM estimation (survminer), ggplot2 + ggprism."
    )

    paste(lines, collapse = "\n")
}

.pretty_size <- function(bytes) {
    if (is.na(bytes)) return("?")
    if (bytes < 1024L) return(sprintf("%d B", bytes))
    if (bytes < 1024L ^ 2L) return(sprintf("%.1f KB", bytes / 1024))
    sprintf("%.1f MB", bytes / 1024 ^ 2)
}
