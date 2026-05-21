# basic_workflow.R
# Survival pipeline: Kaplan-Meier, Cox PH with auto covariate triage,
# Schoenfeld PH testing, and Cox-linear-predictor risk stratification.
#
# Entry point: run_survival_analysis(data, covariates = NULL,
#                                    risk_strata_col = NULL,
#                                    risk_strata_method = "median")
#
# The `data` argument is the list returned by load_example_data()/load_user_data().

suppressPackageStartupMessages(library(survival))

run_survival_analysis <- function(data,
                                  covariates = NULL,
                                  risk_strata_col = NULL,
                                  risk_strata_method = "median") {

    cat("\n=== Running survival analysis ===\n\n")

    clinical   <- data$clinical
    event_col  <- data$event_col
    time_col   <- data$time_col
    strata_col <- data$strata_col

    .validate_survival_data(clinical, event_col, time_col)

    # ---- (1) Overall Kaplan-Meier ----
    cat("1. Kaplan-Meier (overall)...\n")
    km_formula <- as.formula(sprintf("Surv(%s, %s) ~ 1", time_col, event_col))
    km_overall <- survfit(km_formula, data = clinical)
    median_surv     <- summary(km_overall)$table["median"]
    median_reliable <- .median_is_reliable(km_overall)

    max_time <- max(clinical[[time_col]], na.rm = TRUE)
    landmark_times <- if (max_time > 3) c(1, 3, 5) else c(0.5, 1, 2)
    landmark_times <- landmark_times[landmark_times < max_time]
    landmark_surv  <- .landmark_survival(km_overall, landmark_times)
    median_followup <- .median_followup(clinical, time_col, event_col)

    event_rate   <- mean(clinical[[event_col]])
    n_censored   <- sum(clinical[[event_col]] == 0L)
    pct_censored <- round(100 * n_censored / nrow(clinical), 1)

    cat(sprintf("   Events:   %d / %d (%.1f%% event rate)\n",
                sum(clinical[[event_col]]), nrow(clinical), 100 * event_rate))
    cat(sprintf("   Censored: %d / %d (%.1f%%)\n",
                n_censored, nrow(clinical), pct_censored))
    cat(sprintf("   Median follow-up (reverse KM): %.2f years\n", median_followup))

    if (event_rate < 0.20 && pct_censored > 80) {
        cat(sprintf("\n   NOTE: heavy censoring (%.1f%% censored, %.1f%% event rate).\n",
                    pct_censored, 100 * event_rate))
        cat("   The KM curve may drop steeply in the tail because the at-risk set shrinks.\n")
        cat("   Use landmark survival rates rather than tail medians.\n")
    }

    if (median_reliable) {
        cat(sprintf("   Median survival: %.2f years\n", median_surv))
    } else {
        cat("   Median survival: NOT REACHED (KM curve does not cross 50%)\n")
    }
    cat("   Landmark survival rates:\n")
    for (i in seq_len(nrow(landmark_surv))) {
        cat(sprintf("     %g-yr OS: %.1f%% (95%% CI: %.1f%%-%.1f%%), at-risk N: %d\n",
                    landmark_surv$time[i],
                    100 * landmark_surv$survival[i],
                    100 * landmark_surv$lower_ci[i],
                    100 * landmark_surv$upper_ci[i],
                    landmark_surv$n_risk[i]))
    }
    cat("\n")

    # ---- (2) Stratified KM ----
    km_strata <- NULL
    strata_logrank <- NULL
    if (!is.null(strata_col) && strata_col %in% colnames(clinical)) {
        cat(sprintf("2. Kaplan-Meier by %s ...\n", strata_col))
        strata_data <- clinical[!is.na(clinical[[strata_col]]), ]
        strata_formula <- as.formula(sprintf("Surv(%s, %s) ~ %s",
                                             time_col, event_col, strata_col))
        km_strata <- survfit(strata_formula, data = strata_data)
        strata_logrank <- survdiff(strata_formula, data = strata_data)
        lr_p <- 1 - pchisq(strata_logrank$chisq, length(strata_logrank$n) - 1)
        cat(sprintf("   Groups: %s\n",
                    paste(names(strata_logrank$n), "=",
                          strata_logrank$n, collapse = ", ")))
        cat(sprintf("   Log-rank chi-sq: %.2f, df %d, p %s\n",
                    strata_logrank$chisq,
                    length(strata_logrank$n) - 1,
                    format.pval(lr_p, digits = 3)))

        strata_tbl <- summary(km_strata)$table
        if (is.matrix(strata_tbl)) {
            unreliable <- rownames(strata_tbl)[is.na(strata_tbl[, "0.95UCL"])]
            if (length(unreliable) > 0L) {
                cat(sprintf("   NOTE: median NOT reliable for: %s\n",
                            paste(sub(sprintf("^%s=", strata_col), "",
                                      unreliable), collapse = ", ")))
            }
        }
        cat("\n")
    } else {
        cat("2. Skipping stratified KM (no strata column)\n\n")
    }

    # ---- (3) Cox PH ----
    cat("3. Cox proportional hazards...\n")
    diagnostics <- list()
    missing_assessment <- list()
    exclude_cols <- c(event_col, time_col, "sample_id", "risk_group")
    candidates <- setdiff(colnames(clinical), exclude_cols)
    for (col in candidates) {
        pct_missing <- mean(is.na(clinical[[col]]))
        if (pct_missing > 0.05) {
            has_val <- !is.na(clinical[[col]])
            ev_with    <- mean(clinical[[event_col]][has_val])
            ev_without <- mean(clinical[[event_col]][!has_val])
            tbl <- table(group = ifelse(has_val, "non_missing", "missing"),
                         event = clinical[[event_col]])
            p_val <- tryCatch(fisher.test(tbl)$p.value,
                              error = function(e) NA_real_)
            informative <- !is.na(p_val) && p_val < 0.05
            missing_assessment[[col]] <- list(
                n_missing             = sum(!has_val),
                pct_missing           = round(100 * pct_missing, 1),
                event_rate_missing    = round(ev_without, 3),
                event_rate_nonmissing = round(ev_with, 3),
                fisher_p              = p_val,
                informative           = informative
            )
            if (informative) {
                cat(sprintf("   WARNING: informative missingness in '%s' (n=%d, %.1f%%)\n",
                            col, sum(!has_val), 100 * pct_missing))
                cat(sprintf("            event rate %.1f%% (missing) vs %.1f%% (non-missing), Fisher p=%s\n",
                            100 * ev_without, 100 * ev_with,
                            format.pval(p_val, digits = 3)))
            }
        }
    }
    diagnostics$missing_assessment <- missing_assessment

    cox_result <- fit_cox_model(clinical, event_col, time_col, covariates)
    if (!is.null(cox_result$clinical_releveled)) {
        clinical <- cox_result$clinical_releveled
    }
    cat(sprintf("   Concordance (c-index): %.3f\n", cox_result$concordance))
    cat(sprintf("   Significant covariates (p<0.05): %d / %d\n",
                sum(cox_result$coefficients$pval < 0.05, na.rm = TRUE),
                nrow(cox_result$coefficients)))

    n_params <- length(coef(cox_result$model))
    epv <- cox_result$nevent / n_params
    cat(sprintf("   Events per variable (EPV): %.1f%s\n",
                epv, if (epv < 10) "  ** LOW (recommend >= 10)" else " (adequate)"))

    n_in_model <- cox_result$n
    n_excluded <- nrow(clinical) - n_in_model
    if (n_excluded > 0L) {
        cat(sprintf("   Excluded from Cox: %d / %d (%.1f%%) due to missing covariates\n",
                    n_excluded, nrow(clinical),
                    100 * n_excluded / nrow(clinical)))
    }

    if (length(cox_result$dropped_covariates) > 0L) {
        cat("   Dropped covariates:\n")
        for (nm in names(cox_result$dropped_covariates)) {
            cat(sprintf("     - %s: %s\n", nm, cox_result$dropped_covariates[[nm]]))
        }
    }
    cat("\n")

    max_obs_time <- max(clinical[[time_col]], na.rm = TRUE)
    followup_anomaly <- FALSE
    if (!is.na(median_followup) && median_followup < 2 && max_obs_time > 5) {
        followup_anomaly <- TRUE
        cat(sprintf("   WARNING: median follow-up (%.2f yr) very short vs max obs (%.1f yr).\n",
                    median_followup, max_obs_time))
        cat("   Investigate completeness of last-followup dates before interpreting.\n\n")
    }
    diagnostics$followup_anomaly <- followup_anomaly
    diagnostics$max_obs_time     <- max_obs_time

    # ---- (4) PH assumption ----
    cat("4. Testing proportional hazards assumption (Schoenfeld)...\n")
    ph_test  <- test_assumptions(cox_result$model)
    global_p <- ph_test$table["GLOBAL", "p"]
    if (global_p < 0.05) {
        cat(sprintf("   WARNING: global PH test p = %s — assumption may be violated\n",
                    format.pval(global_p, digits = 3)))
        violated <- rownames(ph_test$table)[ph_test$table[, "p"] < 0.05]
        violated <- violated[violated != "GLOBAL"]
        if (length(violated) > 0L) {
            cat(sprintf("   Problematic covariates: %s\n",
                        paste(violated, collapse = ", ")))
        }
    } else {
        cat(sprintf("   PH assumption satisfied (global p = %s)\n",
                    format.pval(global_p, digits = 3)))
    }
    cat("\n")

    # ---- (5) Risk groups ----
    cat("5. Risk stratification...\n")
    risk_col <- risk_strata_col
    if (is.null(risk_col)) {
        risk_groups <- stratify_risk_groups(cox_result$risk_scores,
                                            method = risk_strata_method)
        clinical$risk_group <- risk_groups
        risk_col <- "risk_group"
    }
    risk_data <- clinical[!is.na(clinical[[risk_col]]), ]
    risk_formula <- as.formula(sprintf("Surv(%s, %s) ~ %s",
                                       time_col, event_col, risk_col))
    km_risk      <- survfit(risk_formula, data = risk_data)
    risk_logrank <- survdiff(risk_formula, data = risk_data)
    risk_p <- 1 - pchisq(risk_logrank$chisq, length(risk_logrank$n) - 1)
    cat(sprintf("   Risk-group log-rank chi-sq: %.2f, df %d, p %s\n",
                risk_logrank$chisq, length(risk_logrank$n) - 1,
                format.pval(risk_p, digits = 3)))
    tab <- table(clinical[[risk_col]])
    cat(sprintf("   Groups: %s\n\n",
                paste(names(tab), "=", tab, collapse = ", ")))

    # ---- assemble ----
    result <- list(
        km_overall          = km_overall,
        km_strata           = km_strata,
        km_risk             = km_risk,
        strata_logrank      = strata_logrank,
        risk_logrank        = risk_logrank,
        cox                 = cox_result,
        ph_test             = ph_test,
        clinical            = clinical,
        event_col           = event_col,
        time_col            = time_col,
        strata_col          = strata_col,
        risk_col            = risk_col,
        dataset_name        = data$dataset_name,
        description         = data$description,
        report_context      = data$report_context,
        n_total             = nrow(clinical),
        n_events            = sum(clinical[[event_col]]),
        median_survival     = median_surv,
        concordance         = cox_result$concordance,
        risk_strata_method  = risk_strata_method,
        landmark_survival   = landmark_surv,
        median_followup     = median_followup,
        median_reliable     = median_reliable,
        epv                 = epv,
        n_excluded          = n_excluded,
        dropped_covariates  = cox_result$dropped_covariates,
        reference_levels    = cox_result$reference_levels,
        diagnostics         = diagnostics
    )

    cat("okay Survival analysis completed successfully!\n")
    cat(sprintf("  c-index: %.3f\n", cox_result$concordance))
    cat(sprintf("  Events:  %d / %d\n", result$n_events, result$n_total))
    if (median_reliable) {
        cat(sprintf("  Median survival: %.2f years\n", median_surv))
    } else {
        cat("  Median survival: Not reached\n")
        if (nrow(landmark_surv) > 0L) {
            best <- landmark_surv[nrow(landmark_surv), ]
            cat(sprintf("  %g-year survival: %.1f%%\n",
                        best$time, 100 * best$survival))
        }
    }
    invisible(result)
}

# -------- Cox fitter --------

fit_cox_model <- function(clinical, event_col, time_col, covariates = NULL) {
    dropped_covariates <- list()

    if (is.null(covariates)) {
        exclude <- c(event_col, time_col, "sample_id", "risk_group")
        candidates <- setdiff(colnames(clinical), exclude)
        covariates <- character(0)
        for (col in candidates) {
            vals <- clinical[[col]]
            pct_non_na <- mean(!is.na(vals))
            n_unique   <- length(unique(na.omit(vals)))
            usable <- pct_non_na >= 0.80 && n_unique > 1L &&
                n_unique < nrow(clinical) * 0.9
            if (!usable) {
                reasons <- c()
                if (pct_non_na < 0.80) reasons <- c(reasons,
                    sprintf("too many missing (%.1f%%)", 100 * (1 - pct_non_na)))
                if (n_unique <= 1L) reasons <- c(reasons, "only 1 unique value")
                if (n_unique >= nrow(clinical) * 0.9) reasons <- c(reasons, "ID-like")
                if (length(reasons) > 0L) {
                    dropped_covariates[[col]] <- paste(reasons, collapse = "; ")
                }
                next
            }
            if (is.factor(vals) || is.character(vals)) {
                tab <- table(vals)
                if (any(tab < 5L)) {
                    rare <- names(tab[tab < 5L])
                    cat(sprintf("   Dropping %s - rare factor level(s): %s\n",
                                col, paste(rare, collapse = ", ")))
                    dropped_covariates[[col]] <-
                        sprintf("rare factor level(s): %s", paste(rare, collapse = ", "))
                    next
                }
            }
            covariates <- c(covariates, col)
        }
    }

    if (length(covariates) == 0L) {
        stop("No valid covariates found for Cox model. ",
             "Pass `covariates = c(...)` explicitly.")
    }

    cat_covs <- covariates[vapply(covariates, function(col)
        is.factor(clinical[[col]]) || is.character(clinical[[col]]),
        logical(1))]
    num_covs <- covariates[vapply(covariates, function(col)
        is.numeric(clinical[[col]]),
        logical(1))]

    if (length(cat_covs) >= 1L && length(num_covs) >= 1L) {
        for (nc in num_covs) {
            for (cc in cat_covs) {
                if (startsWith(cc, paste0(nc, "_")) ||
                    startsWith(cc, paste0(nc, "."))) {
                    cat(sprintf("   Dropping %s - derived from numeric %s\n", cc, nc))
                    dropped_covariates[[cc]] <- sprintf("collinear with numeric %s", nc)
                    covariates <- setdiff(covariates, cc)
                    cat_covs <- setdiff(cat_covs, cc)
                }
            }
        }
    }

    if (length(cat_covs) >= 2L) {
        for (i in seq_along(cat_covs)) {
            for (j in seq_len(i - 1L)) {
                ci <- cat_covs[i]; cj <- cat_covs[j]
                if (!(ci %in% covariates) || !(cj %in% covariates)) next
                complete <- complete.cases(clinical[[ci]], clinical[[cj]])
                if (sum(complete) < 10L) next
                tbl <- table(clinical[[ci]][complete], clinical[[cj]][complete])
                k <- min(nrow(tbl), ncol(tbl))
                if (k < 2L) next
                n <- sum(tbl)
                chi2 <- suppressWarnings(chisq.test(tbl, correct = FALSE)$statistic)
                cramers_v <- sqrt(chi2 / (n * (k - 1L)))
                if (cramers_v > 0.7) {
                    ni <- nlevels(factor(clinical[[ci]]))
                    nj <- nlevels(factor(clinical[[cj]]))
                    to_drop <- if (ni >= nj) ci else cj
                    to_keep <- if (ni >= nj) cj else ci
                    cat(sprintf("   Dropping %s - collinear with %s (Cramer V = %.2f)\n",
                                to_drop, to_keep, cramers_v))
                    dropped_covariates[[to_drop]] <-
                        sprintf("collinear with %s (Cramer V = %.2f)", to_keep, cramers_v)
                    covariates <- setdiff(covariates, to_drop)
                }
            }
        }
    }

    if (length(covariates) == 0L) {
        stop("All covariates were dropped by collinearity checks.")
    }

    reference_levels <- list()
    for (col in covariates) {
        vals <- clinical[[col]]
        if (is.factor(vals) || is.character(vals)) {
            clinical[[col]] <- factor(clinical[[col]])
            tab <- table(clinical[[col]])
            largest <- names(which.max(tab))
            clinical[[col]] <- relevel(clinical[[col]], ref = largest)
            reference_levels[[col]] <- list(
                reference = largest,
                n         = as.integer(tab[largest])
            )
            if (tab[largest] < 50L) {
                cat(sprintf("   WARNING: reference group for %s is '%s' (N=%d) — HRs may be unstable\n",
                            col, largest, tab[largest]))
            }
        }
    }

    cat(sprintf("   Covariates in model: %s\n",
                paste(covariates, collapse = ", ")))
    formula_str <- sprintf("Surv(%s, %s) ~ %s",
                           time_col, event_col,
                           paste(covariates, collapse = " + "))
    cox_formula <- as.formula(formula_str)

    model <- tryCatch(
        coxph(cox_formula, data = clinical, na.action = na.exclude),
        error = function(e) {
            cat("   Cox failed with all covariates — retrying stepwise...\n")
            good <- character(0)
            for (cov in covariates) {
                f <- as.formula(sprintf("Surv(%s, %s) ~ %s",
                                        time_col, event_col, cov))
                m <- tryCatch(coxph(f, data = clinical, na.action = na.exclude),
                              error = function(e2) NULL)
                if (!is.null(m)) good <- c(good, cov)
            }
            if (length(good) == 0L) stop("No covariates could be fit.")
            f2 <- as.formula(sprintf("Surv(%s, %s) ~ %s",
                                     time_col, event_col,
                                     paste(good, collapse = " + ")))
            coxph(f2, data = clinical, na.action = na.exclude)
        }
    )

    smry <- summary(model)
    coef_df <- data.frame(
        variable     = rownames(smry$coefficients),
        coefficient  = smry$coefficients[, "coef"],
        hazard_ratio = smry$coefficients[, "exp(coef)"],
        se           = smry$coefficients[, "se(coef)"],
        hr_lower     = smry$conf.int[, "lower .95"],
        hr_upper     = smry$conf.int[, "upper .95"],
        z            = smry$coefficients[, "z"],
        pval         = smry$coefficients[, "Pr(>|z|)"],
        stringsAsFactors = FALSE,
        row.names = NULL
    )

    list(
        model              = model,
        coefficients       = coef_df,
        risk_scores        = predict(model, type = "risk"),
        concordance        = smry$concordance[1],
        formula            = formula_str,
        n                  = model$n,
        nevent             = model$nevent,
        dropped_covariates = dropped_covariates,
        reference_levels   = reference_levels,
        clinical_releveled = clinical
    )
}

# -------- PH assumption --------

test_assumptions <- function(cox_model) cox.zph(cox_model)

# -------- risk stratification --------

stratify_risk_groups <- function(risk_scores, method = "median",
                                 n_groups = NULL, cutpoints = NULL) {
    switch(method,
        median = {
            m <- median(risk_scores, na.rm = TRUE)
            ifelse(risk_scores > m, "High Risk", "Low Risk")
        },
        tertiles = {
            q <- quantile(risk_scores, probs = c(1 / 3, 2 / 3), na.rm = TRUE)
            ifelse(risk_scores <= q[1], "Low Risk",
                   ifelse(risk_scores <= q[2], "Medium Risk", "High Risk"))
        },
        quartiles = {
            q <- quantile(risk_scores, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
            ifelse(risk_scores <= q[1], "Q1 (Lowest)",
                   ifelse(risk_scores <= q[2], "Q2",
                          ifelse(risk_scores <= q[3], "Q3", "Q4 (Highest)")))
        },
        custom = {
            if (is.null(cutpoints)) stop("custom method needs `cutpoints`")
            cut(risk_scores, breaks = c(-Inf, cutpoints, Inf),
                labels = sprintf("Group %d", seq_along(cutpoints) + 1L))
        },
        stop(sprintf("Unknown risk stratification method: %s", method))
    )
}

# -------- helpers --------

.landmark_survival <- function(km_fit, times = c(1, 3, 5)) {
    s <- summary(km_fit, times = times, extend = TRUE)
    data.frame(
        time     = s$time,
        survival = round(s$surv, 4),
        lower_ci = round(s$lower, 4),
        upper_ci = round(s$upper, 4),
        n_risk   = s$n.risk,
        stringsAsFactors = FALSE
    )
}

.median_followup <- function(clinical, time_col, event_col) {
    reverse_event <- 1L - clinical[[event_col]]
    f <- Surv(clinical[[time_col]], reverse_event)
    fit <- survfit(f ~ 1)
    summary(fit)$table["median"]
}

.median_is_reliable <- function(km_fit) {
    tbl <- summary(km_fit)$table
    ucl <- tbl["0.95UCL"]; med_t <- tbl["median"]
    if (is.na(ucl) || is.na(med_t)) return(FALSE)
    idx <- which.min(abs(km_fit$time - med_t))
    km_fit$n.risk[idx] >= 20L
}

.validate_survival_data <- function(clinical, event_col, time_col) {
    if (!event_col %in% colnames(clinical)) {
        stop(sprintf("Event column '%s' not in data", event_col))
    }
    if (!time_col %in% colnames(clinical)) {
        stop(sprintf("Time column '%s' not in data", time_col))
    }
    if (!is.numeric(clinical[[time_col]])) {
        stop(sprintf("Time column '%s' must be numeric", time_col))
    }
    if (!all(clinical[[event_col]] %in% c(0L, 1L), na.rm = TRUE)) {
        stop(sprintf("Event column '%s' must be 0/1. Found: %s",
                     event_col,
                     paste(unique(clinical[[event_col]]), collapse = ", ")))
    }
    if (any(clinical[[time_col]] < 0, na.rm = TRUE)) {
        warning("Negative survival times detected")
    }
    n_events <- sum(clinical[[event_col]], na.rm = TRUE)
    if (n_events < 5L) warning(sprintf("Only %d events — results unreliable", n_events))
    if (n_events == nrow(clinical)) warning("No censoring — check event coding")
    cat(sprintf("  Data validated: %d patients, %d events\n",
                nrow(clinical), n_events))
}
