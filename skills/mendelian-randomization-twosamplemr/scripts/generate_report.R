# ============================================================================
# Two-sample MR — structured PDF report
# ----------------------------------------------------------------------------
# Public function:
#   generate_report(mr_results, sensitivity, dat, output_dir = "mr_results")
#
# Output preference:
#   1. R Markdown -> PDF via xelatex (rmarkdown + tinytex)
#   2. R Markdown -> HTML fallback
#   3. Base R graphics PDF as last resort
# ============================================================================

#' Render an MR analysis report.
#'
#' @param mr_results  Output of run_mr().
#' @param sensitivity Output of run_sensitivity().
#' @param dat         Harmonised data frame.
#' @param output_dir  Output directory (default "mr_results").
generate_report <- function(mr_results, sensitivity, dat,
                            output_dir = "mr_results") {
    cat("\n=== Generating MR analysis report ===\n\n")
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

    rendered <- FALSE
    if (requireNamespace("rmarkdown", quietly = TRUE)) {
        rmd_path <- file.path(output_dir, "mr_report.Rmd")
        writeLines(.compose_rmd(mr_results, sensitivity, dat, output_dir),
                   rmd_path)

        rendered <- .try_render(rmd_path, output_dir,
                                rmarkdown::pdf_document(
                                    toc          = FALSE,
                                    latex_engine = "xelatex"),
                                "mr_report.pdf", "PDF")
        if (!rendered) {
            rendered <- .try_render(rmd_path, output_dir,
                                    "html_document",
                                    "mr_report.html",
                                    "HTML (fallback)")
        }
        if (file.exists(rmd_path)) file.remove(rmd_path)
    } else {
        cat("  rmarkdown not installed — using base R PDF\n")
    }

    if (!rendered) .render_base_pdf(mr_results, sensitivity, dat, output_dir)

    cat("\n✓ Report generated successfully!\n")
    invisible(NULL)
}

# --- internal: try a single rmarkdown::render call --------------------------

.try_render <- function(rmd_path, output_dir, output_format,
                        output_file, label) {
    tryCatch({
        rmarkdown::render(rmd_path,
                          output_format = output_format,
                          output_file   = output_file,
                          output_dir    = output_dir,
                          quiet         = TRUE)
        cat("  saved (", label, "): ",
            file.path(output_dir, output_file), "\n", sep = "")
        TRUE
    }, error = function(e) {
        cat("  ", label, " rendering failed: ",
            conditionMessage(e), "\n", sep = "")
        FALSE
    })
}

# --- internal: compose the Rmd ---------------------------------------------

.compose_rmd <- function(mr_results, sensitivity, dat, output_dir) {
    exposure <- unique(dat$exposure)[1]
    outcome  <- unique(dat$outcome)[1]
    n_inst   <- nrow(dat)
    date_str <- format(Sys.Date(), "%B %d, %Y")

    ivw  <- mr_results[mr_results$method == "Inverse variance weighted", ]
    het  <- sensitivity$heterogeneity
    plei <- sensitivity$pleiotropy

    fstats <- (dat$beta.exposure / dat$se.exposure)^2
    mean_f <- mean(fstats); min_f <- min(fstats); n_weak <- sum(fstats < 10)

    ivw_sig    <- ivw$pval[1] < 0.05
    direction  <- if (ivw$b[1] > 0) "positive" else "negative"
    sig_text   <- if (ivw_sig) "statistically significant"
                               else "non-significant"
    het_ok     <- all(het$Q_pval > 0.05)
    plei_ok    <- all(plei$pval > 0.05)
    methods_ok <- length(unique(sign(mr_results$b))) == 1
    nonsig     <- mr_results$method[mr_results$pval >= 0.05]
    discordant <- mr_results$method[sign(mr_results$b) != sign(ivw$b)]

    # Tables
    table_rows <- paste(vapply(seq_len(nrow(mr_results)), function(i)
        sprintf("| %s | %.4f | %.4f | %.2e | %d |",
                mr_results$method[i], mr_results$b[i], mr_results$se[i],
                mr_results$pval[i], mr_results$nsnp[i]),
        FUN.VALUE = character(1)
    ), collapse = "\n")

    het_lines <- paste(vapply(seq_len(nrow(het)), function(i)
        sprintf("- %s: Q = %.2f, p = %.2e%s",
                het$method[i], het$Q[i], het$Q_pval[i],
                if (het$Q_pval[i] < 0.05) " **(significant)**" else ""),
        FUN.VALUE = character(1)
    ), collapse = "\n")

    plei_text <- sprintf(
        "- MR-Egger intercept = %.4f (SE = %.4f, p = %.2e)%s",
        plei$egger_intercept[1], plei$se[1], plei$pval[1],
        if (plei$pval[1] < 0.05) " **(significant)**" else ""
    )

    if (!is.null(sensitivity$directionality)) {
        d <- sensitivity$directionality
        dir_text <- sprintf(
            paste0("- Steiger test: %s ",
                   "(p = %.2e, R^2^ exposure = %.4f, R^2^ outcome = %.4f)"),
            if (d$correct_causal_direction[1]) "**correct** direction"
                else "**INCORRECT** direction",
            d$steiger_pval[1], d$snp_r2.exposure[1], d$snp_r2.outcome[1])
        if (isTRUE(sensitivity$steiger_binary_warning)) {
            dir_text <- paste0(dir_text,
                "\n- **Note:** Outcome is binary. R^2^ uses a quantitative ",
                "approximation because case/control or EAF was unavailable. ",
                "For accurate results, supply `ncase`, `ncontrol`, `eaf` and ",
                "let the script call `get_r_from_lor()`.")
        }
    } else {
        dir_text <- "- Steiger test: not available (sample size missing)"
    }

    presso_text <- ""
    if (!is.null(sensitivity$mr_presso)) {
        gp <- sensitivity$mr_presso$`MR-PRESSO results`$`Global Test`$Pvalue
        presso_text <- paste0(
            "**MR-PRESSO Outlier Detection:**\n\n",
            sprintf("- Global test p = %.2e", gp))
        if (gp < 0.05) {
            presso_text <- paste0(presso_text,
                " **(significant — outliers present)**\n")
            ot <- sensitivity$mr_presso$`MR-PRESSO results`$`Outlier Test`
            if (!is.null(ot)) {
                idx <- which(ot$Pvalue < 0.05)
                if (length(idx) > 0) {
                    presso_text <- paste0(presso_text,
                        "- Outlier SNPs: ",
                        paste(dat$SNP[idx], collapse = ", "), "\n")
                }
            }
            main_res <- sensitivity$mr_presso$`Main MR results`
            if (nrow(main_res) >= 2) {
                presso_text <- paste0(presso_text, sprintf(
                    "- Outlier-corrected IVW: beta = %.4f, p = %.2e\n",
                    main_res$`Causal Estimate`[2],
                    main_res$`P-value`[2]))
            }
        } else {
            presso_text <- paste0(presso_text,
                " (no significant outliers)\n")
        }
        presso_text <- paste0(presso_text, "\n")
    }

    outlier_text <- ""
    if (!is.null(sensitivity$outlier_snps) &&
        nrow(sensitivity$outlier_snps) > 0) {
        outlier_text <- paste0("**Discordant instruments:**\n\n",
            "These SNPs show effects opposite to IVW and may be pleiotropic:\n\n")
        for (j in seq_len(nrow(sensitivity$outlier_snps))) {
            outlier_text <- paste0(outlier_text, sprintf("- %s: beta = %.4f\n",
                sensitivity$outlier_snps$SNP[j],
                sensitivity$outlier_snps$b[j]))
        }
        outlier_text <- paste0(outlier_text, "\n")
    }

    # Leave-one-out
    loo <- sensitivity$leaveoneout
    n_loo  <- nrow(loo) - 1
    all_b  <- loo$b[nrow(loo)]
    loo_rng <- range(loo$b[seq_len(n_loo)])
    pct_chg <- abs((loo$b[seq_len(n_loo)] - all_b) / all_b) * 100
    n_infl  <- sum(pct_chg > 20)
    loo_text <- sprintf(
        "- Leave-one-out: %d combinations, beta range %.4f to %.4f",
        n_loo, loo_rng[1], loo_rng[2])
    if (n_infl > 0) {
        loo_text <- paste0(loo_text,
            sprintf(" (**%d influential SNP(s)**, >20%% shift)", n_infl))
    } else {
        loo_text <- paste0(loo_text,
            " (no SNP shifts the estimate by >20%%, **robust**)")
    }

    # Evidence
    evidence <- if (ivw_sig && methods_ok && het_ok && plei_ok)
        "**Strong** — IVW significant, all methods concordant, no heterogeneity or pleiotropy."
    else if (ivw_sig && methods_ok)
        "**Suggestive** — IVW significant and concordant, but sensitivity concerns."
    else if (ivw_sig)
        "**Weak** — IVW significant but methods disagree or sensitivity violations."
    else
        "**Insufficient** — IVW not significant at p < 0.05."

    # Figures
    fig_section <- ""
    figs <- list(
        c("mr_scatter_plot.png",     "Scatter plot",
          "SNP-exposure vs SNP-outcome effects with method regression lines."),
        c("mr_forest_plot.png",      "Forest plot",
          "Per-SNP Wald ratios and combined estimates."),
        c("mr_funnel_plot.png",      "Funnel plot",
          "Precision vs effect; asymmetry suggests directional pleiotropy."),
        c("mr_leaveoneout_plot.png", "Leave-one-out plot",
          "IVW stability when each instrument is removed.")
    )
    for (f in figs) {
        if (file.exists(file.path(output_dir, f[1]))) {
            fig_section <- paste0(fig_section,
                "\n### ", f[2], "\n\n", f[3], "\n\n",
                "![", f[2], "](", f[1], "){width=95%}\n\n",
                "\\newpage\n\n")
        }
    }

    paste0(
"---
title: \"Mendelian Randomization Analysis Report\"
subtitle: \"", exposure, " \\u2192 ", outcome, "\"
date: \"", date_str, "\"
output:
  pdf_document:
    toc: false
    latex_engine: xelatex
---

## Introduction

This report presents the results of a **two-sample Mendelian Randomization (MR)**
analysis testing whether **", exposure, "** (exposure) causally affects
**", outcome, "** (outcome). MR uses genetic variants as instrumental variables
to estimate causal effects from observational data, exploiting the random
allocation of alleles at conception to approximate a natural randomised trial.

## Methods

**", n_inst, "** independent genetic variants served as instrumental variables
for the exposure at genome-wide significance (p < 5 × 10^-8^), LD-clumped
at r^2^ < 0.001 within a 10 Mb window. Exposure and outcome effects were
harmonised to align effect alleles.

Four MR estimators were applied:

1. **Inverse-variance weighted (IVW)** — primary estimate; assumes balanced pleiotropy.
2. **MR-Egger** — allows directional pleiotropy; intercept tests for bias.
3. **Weighted median** — consistent if ≥ 50% of weight is from valid instruments.
4. **Weighted mode** — consistent if the plurality of instruments share a causal effect.

Sensitivity tests: Cochran's Q (heterogeneity), MR-Egger intercept (pleiotropy),
MR-PRESSO (outlier detection when Q is significant), Steiger (causal direction),
and leave-one-out (influence).

**Instrument strength:** mean F-statistic = ", round(mean_f, 1),
        " (min ", round(min_f, 1), "). ",
        if (n_weak > 0) paste0(n_weak,
            " instrument(s) with F < 10 (weak instruments bias toward null). ")
        else "",
        if (mean_f >= 10) "Instruments are sufficiently strong (F > 10).\n\n"
        else "**Warning:** Mean F < 10 — weak-instrument bias suspected.\n\n",

"## Results

### Primary MR estimates

| Method | Beta | SE | P-value | nSNP |
|--------|-----:|---:|--------:|-----:|
", table_rows, "

The IVW estimate indicates a **", sig_text, "** ", direction, " effect of ",
exposure, " on ", outcome,
" ($\\beta$ = ", round(ivw$b[1], 4),
", SE = ", round(ivw$se[1], 4),
", p = ", formatC(ivw$pval[1], format = "e", digits = 2), ").

",
        if (length(nonsig) > 0) paste0(
            "**Note:** Non-significant method(s): ",
            paste(nonsig, collapse = ", "), ".\n\n") else "",
        if (length(discordant) > 0) paste0(
            "**Warning:** ", paste(discordant, collapse = ", "),
            " point in the opposite direction to IVW.\n\n") else "",

"### Sensitivity analyses

**Heterogeneity (Cochran's Q):**

", het_lines, "

",
        if (het_ok) "No significant heterogeneity detected.\n\n"
        else "Significant heterogeneity — some instruments may be invalid.\n\n",

"**Directional pleiotropy:**

", plei_text, "

",
        if (plei_ok) "No evidence of directional pleiotropy.\n\n"
        else "Directional pleiotropy detected — IVW may be biased.\n\n",

"**Causal direction:**

", dir_text, "

**Leave-one-out:**

", loo_text, "

", presso_text, outlier_text,

"\\newpage

## Figures
", fig_section,

"## Conclusions

**Evidence for causality of ", exposure, " -> ", outcome, ":** ", evidence, "

### Caveats

- MR estimates reflect lifelong genetically-predicted differences, not acute interventions.
- Results are specific to the ancestry of the source GWAS.
- Standard MR assumes a linear dose-response.
- Winner's curse may inflate effects if instruments were discovered in the same data.
- Sample overlap between exposure and outcome GWAS can bias toward observational estimates.
")
}

# --- base R PDF fallback ----------------------------------------------------

.render_base_pdf <- function(mr_results, sensitivity, dat, output_dir) {
    suppressPackageStartupMessages({
        library(TwoSampleMR); library(ggplot2); library(ggprism)
    })

    pdf_path <- file.path(output_dir, "mr_report.pdf")
    exposure <- unique(dat$exposure)[1]
    outcome  <- unique(dat$outcome)[1]
    ivw  <- mr_results[mr_results$method == "Inverse variance weighted", ]
    het  <- sensitivity$heterogeneity
    plei <- sensitivity$pleiotropy

    grDevices::pdf(pdf_path, width = 11, height = 8.5)

    par(mar = c(1, 1, 1, 1)); plot.new()
    graphics::text(0.5, 0.92, "Mendelian Randomization Analysis Report",
                   cex = 2, font = 2)
    graphics::text(0.5, 0.85,
                   paste(exposure, "->", outcome), cex = 1.4)
    graphics::text(0.5, 0.80, format(Sys.Date(), "%B %d, %Y"),
                   cex = 1, col = "gray40")

    y <- 0.70
    graphics::text(0.05, y, "Primary MR Results:", cex = 1.2,
                   font = 2, adj = 0)
    for (i in seq_len(nrow(mr_results))) {
        y <- y - 0.04
        graphics::text(0.05, y,
            sprintf("  %s:  beta=%.4f  SE=%.4f  p=%.2e  (n=%d)",
                    mr_results$method[i], mr_results$b[i],
                    mr_results$se[i], mr_results$pval[i],
                    mr_results$nsnp[i]),
            cex = 0.85, adj = 0, family = "mono")
    }

    y <- y - 0.06
    graphics::text(0.05, y, "Sensitivity Analyses:", cex = 1.2,
                   font = 2, adj = 0)
    for (i in seq_len(nrow(het))) {
        y <- y - 0.04
        graphics::text(0.05, y,
            sprintf("  Het (%s): Q=%.2f, p=%.2e",
                    het$method[i], het$Q[i], het$Q_pval[i]),
            cex = 0.85, adj = 0, family = "mono")
    }
    y <- y - 0.04
    graphics::text(0.05, y,
        sprintf("  Egger intercept: %.4f, p=%.2e",
                plei$egger_intercept[1], plei$pval[1]),
        cex = 0.85, adj = 0, family = "mono")

    methods_ok <- length(unique(sign(mr_results$b))) == 1
    het_ok     <- all(het$Q_pval > 0.05)
    plei_ok    <- all(plei$pval > 0.05)
    ivw_sig    <- ivw$pval[1] < 0.05
    verdict <- if (ivw_sig && methods_ok && het_ok && plei_ok)
        "Strong evidence for causal effect"
    else if (ivw_sig && methods_ok)
        "Suggestive evidence (sensitivity concerns)"
    else if (ivw_sig)
        "Weak evidence (methods disagree or sensitivity violations)"
    else
        "Insufficient evidence (IVW not significant)"

    y <- y - 0.07
    graphics::text(0.05, y, "Conclusion:", cex = 1.2, font = 2, adj = 0)
    y <- y - 0.05
    graphics::text(0.05, y, verdict, cex = 1, adj = 0)

    tryCatch(print(.styled_or_raw(mr_scatter_plot(mr_results, dat)[[1]])),
             error = function(e) NULL)
    tryCatch(print(.styled_or_raw(mr_forest_plot(sensitivity$singlesnp)[[1]])),
             error = function(e) NULL)
    tryCatch(print(.styled_or_raw(mr_funnel_plot(sensitivity$singlesnp)[[1]])),
             error = function(e) NULL)
    tryCatch(print(.styled_or_raw(
        mr_leaveoneout_plot(sensitivity$leaveoneout)[[1]])),
        error = function(e) NULL)

    grDevices::dev.off()
    cat("  saved (base R): ", pdf_path, "\n", sep = "")
}

.styled_or_raw <- function(p) {
    tryCatch(p + theme_prism(base_size = 12), error = function(e) p)
}
