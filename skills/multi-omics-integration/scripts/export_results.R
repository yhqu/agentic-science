# =============================================================================
# Multi-omics integration: results export
# -----------------------------------------------------------------------------
# Writes the canonical MOFA result bundle:
#   * factor_values.csv                       (samples x factors)
#   * weights_<view>.csv                      (features x factors per view)
#   * variance_explained_per_factor.csv       (R^2 per factor per view)
#   * variance_explained_total.csv            (total R^2 per view)
#   * top_features_per_factor.csv             (top 20 features per factor/view)
#   * mofa_model.rds                          (full trained model)
#   * analysis_report.md                      (markdown summary, always)
#   * analysis_report.pdf                     (PDF, when rmarkdown + LaTeX
#                                              are available)
#
# Inputs : trained MOFA model
# Outputs: files listed above in `output_dir`
# Example: source("scripts/export_results.R")
#          export_all(model, output_dir = "mofa_results")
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


#' Export the full MOFA result bundle
#'
#' @param model Trained MOFA model.
#' @param output_dir Output directory (created if missing).
export_all <- function(model, output_dir = "mofa_results") {

    cat("\n=== Exporting MOFA results ===\n\n")

    .install_if_missing("MOFA2", bioc = TRUE)
    .install_if_missing("reshape2")
    library(MOFA2)

    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

    factors_wide <- .export_factor_values(model, output_dir)
    views        <- .export_weights(model, output_dir)
    .export_variance(model, output_dir)
    .export_top_features(model, views, output_dir)
    .export_rds(model, output_dir)
    .write_markdown_report(model, factors_wide, views, output_dir)
    .render_pdf_report(model, output_dir)

    files <- list.files(output_dir, recursive = FALSE)
    cat(sprintf("\n  Files in %s/: %d\n", output_dir, length(files)))
    cat("\n=== Export Complete ===\n\n")
    invisible(NULL)
}


# ---- per-artifact writers ----------------------------------------------------

.export_factor_values <- function(model, output_dir) {
    cat("1. Factor values\n")
    factors_long <- get_factors(model, as.data.frame = TRUE)
    factors_wide <- reshape2::dcast(factors_long, sample ~ factor,
                                     value.var = "value")
    path <- file.path(output_dir, "factor_values.csv")
    write.csv(factors_wide, path, row.names = FALSE)
    cat(sprintf("   %d samples x %d factors\n",
                nrow(factors_wide), ncol(factors_wide) - 1L))
    cat(sprintf("   Saved: %s\n\n", path))
    factors_wide
}


.export_weights <- function(model, output_dir) {
    cat("2. Feature weights per view\n")
    weights <- get_weights(model, as.data.frame = TRUE)
    views <- unique(weights$view)
    for (v in views) {
        sub <- weights[weights$view == v, ]
        wide <- reshape2::dcast(sub, feature ~ factor, value.var = "value")
        fname <- sprintf("weights_%s.csv",
                         gsub("[^a-zA-Z0-9]", "_", tolower(v)))
        write.csv(wide, file.path(output_dir, fname), row.names = FALSE)
        cat(sprintf("   %s: %d features x %d factors -> %s\n",
                    v, nrow(wide), ncol(wide) - 1L, fname))
    }
    cat("\n")
    views
}


.export_variance <- function(model, output_dir) {
    cat("3. Variance explained\n")
    r2 <- get_variance_explained(model)
    per_factor <- r2$r2_per_factor[[1L]]
    total      <- r2$r2_total[[1L]]

    per_df <- as.data.frame(per_factor)
    per_df$Factor <- rownames(per_df)
    write.csv(per_df,
              file.path(output_dir, "variance_explained_per_factor.csv"),
              row.names = FALSE)

    total_df <- data.frame(View = names(total),
                           Total_R2 = as.numeric(total))
    write.csv(total_df,
              file.path(output_dir, "variance_explained_total.csv"),
              row.names = FALSE)

    cat("   Saved: variance_explained_per_factor.csv\n")
    cat("   Saved: variance_explained_total.csv\n\n")
}


.export_top_features <- function(model, views, output_dir) {
    cat("4. Top features per factor\n")
    weights <- get_weights(model, as.data.frame = TRUE)
    per_factor <- get_variance_explained(model)$r2_per_factor[[1L]]

    rows <- list()
    for (f in rownames(per_factor)) {
        for (v in views) {
            s <- weights[weights$factor == f & weights$view == v, ]
            s <- s[order(abs(s$value), decreasing = TRUE), ]
            t <- head(s, 20L)
            if (nrow(t) > 0L) {
                t$rank <- seq_len(nrow(t))
                rows[[paste(f, v)]] <- t
            }
        }
    }
    top_df <- do.call(rbind, rows)
    path <- file.path(output_dir, "top_features_per_factor.csv")
    write.csv(top_df, path, row.names = FALSE)
    cat(sprintf("   %d top features across factor x view combinations\n",
                nrow(top_df)))
    cat(sprintf("   Saved: %s\n\n", path))
}


.export_rds <- function(model, output_dir) {
    cat("5. MOFA model object (RDS)\n")
    path <- file.path(output_dir, "mofa_model.rds")
    saveRDS(model, path)
    cat(sprintf("   Saved: %s\n", path))
    cat("   (load with: model <- readRDS('mofa_results/mofa_model.rds'))\n\n")
}


# ---- markdown report ---------------------------------------------------------

.write_markdown_report <- function(model, factors_wide, views, output_dir) {
    cat("6. Markdown summary report\n")
    r2 <- get_variance_explained(model)
    per_factor <- r2$r2_per_factor[[1L]]
    total      <- r2$r2_total[[1L]]
    params     <- tryCatch(model@cache[["analysis_params"]],
                            error = function(e) list())

    lines <- c(
        "# MOFA+ Multi-Omics Integration Report",
        "",
        sprintf("Date: %s", Sys.Date()),
        sprintf("MOFA2 version: %s", as.character(packageVersion("MOFA2"))),
        "",
        "---",
        "",
        "## 1. Introduction",
        "",
        "Multi-Omics Factor Analysis (MOFA+) identified latent factors capturing",
        "the major sources of variation across the integrated omics layers. Each",
        "factor explains variation in one or more views and can be interpreted",
        "via its variance decomposition, top-weighted features, and",
        "associations with sample metadata.",
        "",
        "## 2. Dataset",
        "",
        sprintf("- Samples: %d", nrow(factors_wide)),
        sprintf("- Views: %s", paste(views, collapse = ", ")),
        sprintf("- Factors inferred: %d", ncol(factors_wide) - 1L),
        ""
    )

    lines <- c(lines,
        "| View | Features | Likelihood |",
        "|------|----------|------------|")
    likelihoods <- tryCatch(params$likelihoods, error = function(e) NULL)
    for (v in views) {
        n_feat <- model@dimensions$D[[v]]
        lik <- if (!is.null(likelihoods)) likelihoods[v] else "gaussian"
        lines <- c(lines, sprintf("| %s | %d | %s |", v, n_feat, lik))
    }

    lines <- c(lines, "",
        "## 3. Variance explained",
        "",
        "### Total variance per view",
        "",
        "| View | R^2 (%) |",
        "|------|---------|")
    for (v in names(total))
        lines <- c(lines, sprintf("| %s | %.1f |", v, total[v]))

    importance <- apply(per_factor, 1, sum)
    top_factors <- names(sort(importance, decreasing = TRUE))[
        seq_len(min(5L, length(importance)))]
    lines <- c(lines, "",
        "### Top factors by total variance",
        "",
        "| Factor | Total R^2 (%) | Dominant view |",
        "|--------|---------------|---------------|")
    for (f in top_factors) {
        total_r2 <- sum(per_factor[f, ])
        dominant <- names(which.max(per_factor[f, ]))
        lines <- c(lines, sprintf("| %s | %.1f | %s |",
                                  f, total_r2, dominant))
    }

    lines <- c(lines, "",
        "## 4. Methods",
        "",
        "MOFA+ (Argelaguet et al., 2020) was applied with the following settings:",
        "",
        sprintf("- Number of factors:    %s", .or_default(params$n_factors,        "15")),
        sprintf("- Convergence mode:     %s", .or_default(params$convergence_mode, "slow")),
        sprintf("- Scale views:          %s", .or_default(params$scale_views,      "TRUE")),
        sprintf("- Random seed:          %s", .or_default(params$seed,             "42")),
        "",
        "## 5. Output files",
        "",
        "| File | Description |",
        "|------|-------------|",
        "| `factor_values.csv` | Sample factor scores |",
        "| `weights_*.csv` | Feature weights per view |",
        "| `variance_explained_per_factor.csv` | R^2 per factor per view |",
        "| `variance_explained_total.csv` | Total R^2 per view |",
        "| `top_features_per_factor.csv` | Top 20 features per factor per view |",
        "| `mofa_model.rds` | Trained model (load with `readRDS()`) |",
        "",
        "## 6. References",
        "",
        "- Argelaguet R, et al. MOFA+: a statistical framework for comprehensive",
        "  integration of multi-modal single-cell data. *Genome Biology* (2020) 21:111.",
        "- Argelaguet R, et al. Multi-Omics Factor Analysis - a framework for",
        "  unsupervised integration of multi-omics data sets.",
        "  *Molecular Systems Biology* (2018) 14:e8124."
    )

    path <- file.path(output_dir, "analysis_report.md")
    writeLines(lines, path)
    cat(sprintf("   Saved: %s\n\n", path))
}


# ---- PDF report (optional) ---------------------------------------------------

.render_pdf_report <- function(model, output_dir) {
    cat("7. PDF report (optional)\n")
    if (!requireNamespace("rmarkdown", quietly = TRUE)) {
        cat("   rmarkdown not installed; skipping PDF\n")
        cat("   Install with: install.packages('rmarkdown')\n")
        return(invisible(NULL))
    }

    has_latex <- tryCatch({
        system2("pdflatex", "--version", stdout = TRUE, stderr = TRUE)
        TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (!has_latex && requireNamespace("tinytex", quietly = TRUE)) {
        has_latex <- tinytex::is_tinytex()
    }
    if (!has_latex) {
        cat("   LaTeX engine not found; skipping PDF\n")
        cat("   Install with: tinytex::install_tinytex()\n")
        return(invisible(NULL))
    }

    abs_output <- normalizePath(output_dir, mustWork = FALSE)
    rmd_path   <- file.path(output_dir, "analysis_report.Rmd")

    rmd <- paste0('---
title: "MOFA+ Multi-Omics Integration Report"
date: "', Sys.Date(), '"
output: pdf_document
---

```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE)
output_dir <- "', abs_output, '"
```

## Dataset summary

```{r}
model <- readRDS(file.path(output_dir, "mofa_model.rds"))
library(MOFA2)
r2 <- get_variance_explained(model)
knitr::kable(as.data.frame(r2$r2_total[[1]]),
             col.names = "Total R^2 (%)", digits = 1)
```

## Variance explained

```{r, out.width="100%"}
knitr::include_graphics(file.path(output_dir, "mofa_variance_per_factor.png"))
```

## Factor scatter

```{r, out.width="85%"}
knitr::include_graphics(file.path(output_dir, "mofa_factor_scatter.png"))
```

\\newpage

## Factor heatmap

```{r, out.width="100%"}
knitr::include_graphics(file.path(output_dir, "mofa_factor_heatmap.png"))
```

## Top feature weights

```{r, out.width="100%"}
knitr::include_graphics(file.path(output_dir, "mofa_top_weights.png"))
```

## References

- Argelaguet R, et al. (2020) MOFA+. *Genome Biology* 21:111.
- Argelaguet R, et al. (2018) Multi-Omics Factor Analysis. *Mol Syst Biol* 14:e8124.
')

    writeLines(rmd, rmd_path)
    tryCatch({
        rmarkdown::render(rmd_path, output_dir = output_dir, quiet = TRUE)
        cat("   Saved: analysis_report.pdf\n")
        unlink(rmd_path)
    }, error = function(e) {
        cat(sprintf("   PDF rendering failed: %s\n", conditionMessage(e)))
        unlink(rmd_path)
    })
}


# ---- helpers -----------------------------------------------------------------

.or_default <- function(value, fallback) {
    if (is.null(value)) return(as.character(fallback))
    as.character(value[1L])
}
