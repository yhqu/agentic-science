# ============================================================================
# Two-sample MR — primary estimators and sensitivity suite
# ----------------------------------------------------------------------------
# Public functions:
#   run_mr(dat)                — IVW, MR-Egger, weighted median, weighted mode
#   run_sensitivity(dat, res)  — heterogeneity, pleiotropy, Steiger, LOO,
#                                single-SNP, MR-PRESSO (auto-triggered)
# Inputs are produced by load_data.R.
# ============================================================================

suppressPackageStartupMessages({
    library(TwoSampleMR)
})

# --- internal helpers --------------------------------------------------------

.compute_fstats <- function(dat) {
    (dat$beta.exposure / dat$se.exposure)^2
}

.print_table_row <- function(method, b, se, pval, nsnp) {
    cat(sprintf("  %-20s %10.4f %10.4f %10.2e %6d\n",
                method, b, se, pval, nsnp))
}

.separator <- function(n = 72) {
    paste(rep("-", n), collapse = "")
}

# --- primary MR -------------------------------------------------------------

#' Primary MR estimates: IVW, MR-Egger, weighted median, weighted mode.
#'
#' Reports per-method beta, SE, p-value, and n-SNP. Computes per-instrument
#' F-statistics and flags weak instruments (F < 10). Checks whether all four
#' methods agree on the sign of the effect and lists any non-significant or
#' discordant ones.
#'
#' @param dat Harmonised data frame from load_data.R.
#' @return Data frame with one row per method (the raw output of
#'   `TwoSampleMR::mr(..., method_list = ...)`).
run_mr <- function(dat) {
    cat("\n=== Primary MR analysis ===\n\n")
    n_snps <- nrow(dat)

    cat("  exposure: ", unique(dat$exposure)[1], "\n", sep = "")
    cat("  outcome : ", unique(dat$outcome)[1],  "\n", sep = "")
    cat("  n SNPs  : ", n_snps, "\n\n", sep = "")

    # --- instrument strength ---
    fstats   <- .compute_fstats(dat)
    mean_f   <- mean(fstats)
    min_f    <- min(fstats)
    n_weak   <- sum(fstats < 10)
    cat("  Instrument strength:\n")
    cat("    mean F = ", round(mean_f, 1),
        " | min F = ",  round(min_f, 1),
        " | weak (F<10) = ", n_weak, "/", n_snps, "\n", sep = "")
    if (n_weak > 0) {
        cat("    ⚠ ", n_weak,
            " weak instrument(s) — bias toward null in two-sample MR\n", sep = "")
    }
    if (mean_f < 10) {
        cat("    ⚠ mean F < 10 — widespread weak-instrument bias suspected\n")
    }
    cat("\n")

    methods <- c("mr_ivw",
                 "mr_egger_regression",
                 "mr_weighted_median",
                 "mr_weighted_mode")
    mr_results <- mr(dat, method_list = methods)

    cat("  Results:\n  ", .separator(), "\n")
    cat(sprintf("  %-20s %10s %10s %10s %6s\n",
                "method", "beta", "SE", "p-value", "nSNP"))
    cat("  ", .separator(), "\n")
    for (i in seq_len(nrow(mr_results))) {
        .print_table_row(mr_results$method[i],
                         mr_results$b[i],
                         mr_results$se[i],
                         mr_results$pval[i],
                         mr_results$nsnp[i])
    }
    cat("  ", .separator(), "\n")

    ivw <- mr_results[mr_results$method == "Inverse variance weighted", ]
    if (nrow(ivw) > 0) {
        direction <- if (ivw$b > 0) "positive" else "negative"
        sig       <- if (ivw$pval < 0.05) "statistically significant"
                                          else "not statistically significant"
        cat("\n  IVW: beta = ", round(ivw$b, 4), " (", sig, ", p = ",
            formatC(ivw$pval, format = "e", digits = 2), ")\n", sep = "")
        cat("  Direction: ", direction, " effect of exposure on outcome\n",
            sep = "")
    }

    nonsig     <- mr_results$method[mr_results$pval >= 0.05]
    discordant <- mr_results$method[sign(mr_results$b) != sign(ivw$b)]
    if (length(discordant) > 0) {
        cat("\n  ⚠ Method disagreement on direction: ",
            paste(discordant, collapse = ", "), "\n", sep = "")
    }
    if (length(nonsig) > 0) {
        cat("  Non-significant methods: ",
            paste(nonsig, collapse = ", "), "\n", sep = "")
        cat("  (Could be low power or a true null — discuss explicitly.)\n")
    }

    cat("\n✓ MR analysis completed successfully! (",
        length(methods), " methods applied)\n", sep = "")
    return(mr_results)
}

# --- sensitivity suite ------------------------------------------------------

#' Sensitivity analyses for a primary MR result.
#'
#' Runs Cochran's Q (heterogeneity), MR-Egger intercept (directional pleiotropy),
#' Steiger test (causal direction), leave-one-out, single-SNP Wald ratios, and
#' MR-PRESSO when Q is significant (if the MRPRESSO package is installed).
#'
#' @param dat         Harmonised data frame from load_data.R.
#' @param mr_results  Output of run_mr().
#' @return List with components: heterogeneity, pleiotropy, mr_presso (or NULL),
#'   directionality (or NULL), leaveoneout, singlesnp, outlier_snps,
#'   steiger_binary_warning.
run_sensitivity <- function(dat, mr_results) {
    cat("\n=== Sensitivity analyses ===\n\n")
    results <- list()

    # ---- (1) Cochran's Q ----
    cat("[1/5] Cochran's Q (heterogeneity)\n")
    results$heterogeneity <- mr_heterogeneity(dat)
    for (i in seq_len(nrow(results$heterogeneity))) {
        q  <- results$heterogeneity$Q[i]
        qp <- results$heterogeneity$Q_pval[i]
        m  <- results$heterogeneity$method[i]
        verdict <- if (qp < 0.05) "SIGNIFICANT heterogeneity"
                                  else "no significant heterogeneity"
        cat("      ", m, ": Q = ", round(q, 2),
            ", p = ", formatC(qp, format = "e", digits = 2),
            " -> ", verdict, "\n", sep = "")
    }

    # ---- (1b) MR-PRESSO if heterogeneity ----
    results$mr_presso <- NULL
    if (any(results$heterogeneity$Q_pval < 0.05)) {
        cat("      heterogeneity detected — invoking MR-PRESSO\n")
        results$mr_presso <- .try_mr_presso(dat)
    }
    cat("\n")

    # ---- (2) MR-Egger intercept ----
    cat("[2/5] MR-Egger intercept (directional pleiotropy)\n")
    results$pleiotropy <- mr_pleiotropy_test(dat)
    egger_int <- results$pleiotropy$egger_intercept[1]
    egger_p   <- results$pleiotropy$pval[1]
    verdict   <- if (egger_p < 0.05) "SIGNIFICANT directional pleiotropy"
                                     else "no evidence of directional pleiotropy"
    cat("      intercept = ", round(egger_int, 4),
        ", p = ", formatC(egger_p, format = "e", digits = 2),
        " -> ", verdict, "\n\n", sep = "")

    # ---- (3) Steiger directionality ----
    cat("[3/5] Steiger directionality\n")
    results$steiger_binary_warning <- FALSE
    dat <- .maybe_compute_liability_r2(dat, results)

    results$directionality <- tryCatch({
        d <- directionality_test(dat)
        direction <- if (d$correct_causal_direction[1]) "CORRECT" else "INCORRECT"
        cat("      causal direction: ", direction, "\n", sep = "")
        cat("      Steiger p-value : ",
            formatC(d$steiger_pval[1], format = "e", digits = 2), "\n", sep = "")
        cat("      R^2 exposure    : ", round(d$snp_r2.exposure[1], 4), "\n",
            sep = "")
        cat("      R^2 outcome     : ", round(d$snp_r2.outcome[1], 4),  "\n",
            sep = "")
        if (results$steiger_binary_warning) {
            cat("      ⚠ binary-outcome R^2 may be approximate\n")
        }
        d
    }, error = function(e) {
        cat("      Steiger test failed (", conditionMessage(e), ")\n",
            sep = "")
        NULL
    })
    cat("\n")

    # ---- (4) Leave-one-out ----
    cat("[4/5] Leave-one-out\n")
    results$leaveoneout <- mr_leaveoneout(dat)
    n_loo  <- nrow(results$leaveoneout) - 1
    range_b <- range(results$leaveoneout$b[seq_len(n_loo)])
    cat("      ", n_loo, " LOO combinations, beta range ",
        round(range_b[1], 4), " to ", round(range_b[2], 4), "\n", sep = "")

    all_b <- results$leaveoneout$b[nrow(results$leaveoneout)]
    pct_change <- abs((results$leaveoneout$b[seq_len(n_loo)] - all_b) / all_b) * 100
    influential <- which(pct_change > 20)
    if (length(influential) > 0) {
        cat("      ⚠ influential SNPs (>20% shift when removed):\n")
        for (idx in influential) {
            cat("        ", results$leaveoneout$SNP[idx],
                " -> ", round(pct_change[idx], 1),
                "% change\n", sep = "")
        }
    } else {
        cat("      no single SNP shifts the estimate by >20% (robust)\n")
    }
    cat("\n")

    # ---- (5) Single-SNP Wald ratios ----
    cat("[5/5] Single-SNP Wald ratios\n")
    results$singlesnp <- mr_singlesnp(dat)
    n_single <- nrow(results$singlesnp) - 1
    cat("      computed Wald ratios for ", n_single, " instruments\n",
        sep = "")

    ivw_b <- mr_results$b[mr_results$method == "Inverse variance weighted"]
    snp_estimates  <- results$singlesnp[seq_len(n_single), ]
    discordant_idx <- which(sign(snp_estimates$b) != sign(ivw_b))
    results$outlier_snps <- NULL
    if (length(discordant_idx) > 0) {
        results$outlier_snps <- snp_estimates[discordant_idx, ]
        cat("      ⚠ SNPs opposite to IVW direction:\n")
        for (di in discordant_idx) {
            cat("        ", snp_estimates$SNP[di], ": beta = ",
                round(snp_estimates$b[di], 4), "\n", sep = "")
        }
        cat("      Investigate biology before discarding.\n")
    }
    cat("\n")

    # ---- summary ----
    .print_sensitivity_summary(results, length(influential))

    cat("\n✓ Sensitivity analyses completed successfully!\n")
    return(results)
}

# --- internal: liability-scale R² for binary outcomes -----------------------

.maybe_compute_liability_r2 <- function(dat, results) {
    is_binary <- "units.outcome" %in% names(dat) &&
        any(grepl("log odds|log.odds|logOR", dat$units.outcome,
                  ignore.case = TRUE))
    if (!is_binary) return(dat)

    has_cc  <- "ncase.outcome" %in% names(dat) &&
        !all(is.na(dat$ncase.outcome))
    has_eaf <- "eaf.outcome" %in% names(dat) &&
        !all(is.na(dat$eaf.outcome))

    if (has_cc && has_eaf) {
        cat("      binary outcome detected — using get_r_from_lor()\n")
        prevalence <- dat$ncase.outcome[1] /
            (dat$ncase.outcome[1] + dat$ncontrol.outcome[1])
        dat$r.outcome <- get_r_from_lor(
            lor       = dat$beta.outcome,
            af        = dat$eaf.outcome,
            ncase     = dat$ncase.outcome,
            ncontrol  = dat$ncontrol.outcome,
            prevalence = prevalence
        )
    } else {
        cat("      ⚠ binary outcome but case/control or EAF missing — ",
            "R^2 will use quantitative approximation\n", sep = "")
        results$steiger_binary_warning <- TRUE
        assign("results", results, envir = parent.frame())
    }
    dat
}

# --- internal: optional MR-PRESSO ------------------------------------------

.try_mr_presso <- function(dat) {
    if (!requireNamespace("MRPRESSO", quietly = TRUE)) {
        cat("      MRPRESSO not installed — skipping outlier detection.\n")
        cat("      remotes::install_github('rondolab/MR-PRESSO') to enable.\n")
        return(NULL)
    }
    res <- tryCatch(
        MRPRESSO::mr_presso(
            BetaOutcome     = "beta.outcome",
            BetaExposure    = "beta.exposure",
            SdOutcome       = "se.outcome",
            SdExposure      = "se.exposure",
            OUTLIERtest     = TRUE,
            DISTORTIONtest  = TRUE,
            data            = as.data.frame(dat),
            NbDistribution  = 1000,
            SignifThreshold = 0.05
        ),
        error = function(e) {
            cat("      MR-PRESSO failed: ", conditionMessage(e), "\n", sep = "")
            NULL
        }
    )
    if (is.null(res)) return(NULL)

    global_p <- res$`MR-PRESSO results`$`Global Test`$Pvalue
    cat("      MR-PRESSO global test p = ",
        formatC(global_p, format = "e", digits = 2), sep = "")
    if (global_p < 0.05) {
        cat(" -> SIGNIFICANT (outliers present)\n")
        outlier_test <- res$`MR-PRESSO results`$`Outlier Test`
        if (!is.null(outlier_test)) {
            outlier_idx <- which(outlier_test$Pvalue < 0.05)
            if (length(outlier_idx) > 0) {
                cat("      Outlier SNPs:\n")
                for (oi in outlier_idx) {
                    cat("        ", dat$SNP[oi], " (p = ",
                        formatC(outlier_test$Pvalue[oi],
                                format = "e", digits = 2),
                        ")\n", sep = "")
                }
            }
        }
        main_res <- res$`Main MR results`
        if (nrow(main_res) >= 2) {
            cat("      Outlier-corrected IVW: beta = ",
                round(main_res$`Causal Estimate`[2], 4),
                ", p = ", formatC(main_res$`P-value`[2],
                                  format = "e", digits = 2),
                "\n", sep = "")
        }
    } else {
        cat(" -> no significant outliers\n")
    }
    res
}

# --- internal: end-of-run summary ------------------------------------------

.print_sensitivity_summary <- function(results, n_influential) {
    cat("--- Sensitivity summary ---\n")
    het_ok    <- all(results$heterogeneity$Q_pval > 0.05)
    plei_ok   <- all(results$pleiotropy$pval > 0.05)
    dir_ok    <- if (!is.null(results$directionality))
                     results$directionality$correct_causal_direction[1] else NA
    loo_ok    <- n_influential == 0
    out_ok    <- is.null(results$outlier_snps) || nrow(results$outlier_snps) == 0

    cat("  heterogeneity : ",
        if (het_ok) "✓ none significant"
                    else "⚠ detected (see MR-PRESSO)", "\n", sep = "")
    cat("  pleiotropy    : ",
        if (plei_ok) "✓ no directional pleiotropy"
                     else "⚠ directional pleiotropy", "\n", sep = "")
    cat("  directionality: ",
        if (is.na(dir_ok)) "— not testable"
            else if (dir_ok) "✓ correct direction"
                             else "⚠ incorrect direction", "", sep = "")
    if (isTRUE(results$steiger_binary_warning))
        cat(" (binary-outcome R^2 approximate)")
    cat("\n")
    cat("  leave-one-out : ",
        if (loo_ok) "✓ robust"
                    else "⚠ influential SNPs", "\n", sep = "")
    cat("  outlier SNPs  : ",
        if (out_ok) "✓ none discordant"
            else paste0("⚠ ", nrow(results$outlier_snps),
                        " discordant"), "\n", sep = "")
    if (!is.null(results$mr_presso)) {
        gp <- results$mr_presso$`MR-PRESSO results`$`Global Test`$Pvalue
        cat("  MR-PRESSO     : ",
            if (gp < 0.05) "⚠ outliers (corrected IVW reported)"
                           else "✓ no significant outliers",
            "\n", sep = "")
    }
}
