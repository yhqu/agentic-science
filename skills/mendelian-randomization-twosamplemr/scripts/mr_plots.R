# ============================================================================
# Two-sample MR — diagnostic plots
# ----------------------------------------------------------------------------
# Public function:
#   generate_all_plots(mr_results, dat, single_snp_results, leaveoneout_results,
#                      output_dir = "mr_results")
#
# Produces four standard diagnostics (scatter, forest, funnel, leave-one-out)
# in both PNG and SVG. SVG output uses `svglite` if installed and falls back to
# the base R svg() device otherwise.
# ============================================================================

suppressPackageStartupMessages({
    library(TwoSampleMR)
    library(ggplot2)
    library(ggprism)
})

if (requireNamespace("svglite", quietly = TRUE)) {
    library(svglite)
}

# --- internal helpers -------------------------------------------------------

.export_plot <- function(plot, base_png, width = 8, height = 6, dpi = 300) {
    png_path <- sub("\\.(png|svg)$", ".png", base_png)
    ggsave(png_path, plot = plot, width = width, height = height,
           dpi = dpi, device = "png")
    cat("    -> ", png_path, "\n", sep = "")

    svg_path <- sub("\\.(png|svg)$", ".svg", base_png)
    saved_svg <- tryCatch({
        ggsave(svg_path, plot = plot, width = width, height = height,
               device = "svg")
        TRUE
    }, error = function(e) {
        tryCatch({
            grDevices::svg(svg_path, width = width, height = height)
            print(plot)
            grDevices::dev.off()
            TRUE
        }, error = function(e2) FALSE)
    })
    if (saved_svg) cat("    -> ", svg_path, "\n", sep = "")
    else            cat("    (SVG export failed for ", svg_path, ")\n", sep = "")
}

.styled <- function(p) p + theme_prism(base_size = 12)

.plot_height_for_snps <- function(n_snps, baseline = 6, per_snp = 0.3) {
    max(baseline, 3 + n_snps * per_snp)
}

# --- main entry point -------------------------------------------------------

#' Standard MR diagnostic plots.
#'
#' @param mr_results          Output of run_mr().
#' @param dat                 Harmonised data frame.
#' @param single_snp_results  sensitivity$singlesnp from run_sensitivity().
#' @param leaveoneout_results sensitivity$leaveoneout from run_sensitivity().
#' @param output_dir          Directory for PNG/SVG output (default "mr_results").
generate_all_plots <- function(mr_results, dat,
                               single_snp_results,
                               leaveoneout_results,
                               output_dir = "mr_results") {
    cat("\n=== Generating MR diagnostic plots ===\n\n")
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

    n_snps <- nrow(dat)
    saved  <- 0L

    # ---- (1) Scatter ----
    cat("[1/4] Scatter plot (per-SNP exposure vs outcome effects)\n")
    saved <- saved + .render_scatter(mr_results, dat, output_dir)
    cat("\n")

    # ---- (2) Forest ----
    cat("[2/4] Forest plot (individual + combined Wald ratios)\n")
    saved <- saved + .render_forest(single_snp_results, n_snps, output_dir)
    cat("\n")

    # ---- (3) Funnel ----
    cat("[3/4] Funnel plot (precision vs effect size)\n")
    saved <- saved + .render_funnel(single_snp_results, output_dir)
    cat("\n")

    # ---- (4) Leave-one-out ----
    cat("[4/4] Leave-one-out plot (estimate stability)\n")
    saved <- saved + .render_loo(leaveoneout_results, n_snps, output_dir)

    cat("\n✓ All MR plots generated successfully! (", saved,
        " plots saved)\n", sep = "")
    invisible(saved)
}

# --- per-plot renderers -----------------------------------------------------

.render_scatter <- function(mr_results, dat, output_dir) {
    saved <- 0L
    warnings_collected <- character()

    p_list <- tryCatch({
        withCallingHandlers(
            mr_scatter_plot(mr_results, dat),
            warning = function(w) {
                warnings_collected <<- c(warnings_collected,
                                          conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        )
    }, error = function(e) {
        cat("    (scatter plot failed: ", conditionMessage(e), ")\n",
            sep = "")
        NULL
    })

    if (is.null(p_list)) return(0L)

    for (i in seq_along(p_list)) {
        p_list[[i]] <- .styled(p_list[[i]])
        suffix <- if (length(p_list) > 1) paste0("_", i) else ""
        base   <- file.path(output_dir,
                            paste0("mr_scatter_plot", suffix, ".png"))
        withCallingHandlers(
            .export_plot(p_list[[i]], base, width = 9, height = 7),
            warning = function(w) {
                warnings_collected <<- c(warnings_collected,
                                          conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        )
        saved <- saved + 1L
    }

    for (msg in unique(warnings_collected)) {
        cat("    ⚠ ", msg, "\n", sep = "")
    }
    saved
}

.render_forest <- function(single_snp_results, n_snps, output_dir) {
    p_list <- tryCatch(mr_forest_plot(single_snp_results),
                       error = function(e) {
                           cat("    (forest plot failed: ",
                               conditionMessage(e), ")\n", sep = "")
                           NULL
                       })
    if (is.null(p_list)) return(0L)

    saved <- 0L
    h <- .plot_height_for_snps(n_snps)
    for (i in seq_along(p_list)) {
        p_list[[i]] <- .styled(p_list[[i]])
        suffix <- if (length(p_list) > 1) paste0("_", i) else ""
        base   <- file.path(output_dir,
                            paste0("mr_forest_plot", suffix, ".png"))
        .export_plot(p_list[[i]], base, width = 9, height = h)
        saved <- saved + 1L
    }
    saved
}

.render_funnel <- function(single_snp_results, output_dir) {
    p_list <- tryCatch(mr_funnel_plot(single_snp_results),
                       error = function(e) {
                           cat("    (funnel plot failed: ",
                               conditionMessage(e), ")\n", sep = "")
                           NULL
                       })
    if (is.null(p_list)) return(0L)

    saved <- 0L
    for (i in seq_along(p_list)) {
        p_list[[i]] <- .styled(p_list[[i]])
        suffix <- if (length(p_list) > 1) paste0("_", i) else ""
        base   <- file.path(output_dir,
                            paste0("mr_funnel_plot", suffix, ".png"))
        .export_plot(p_list[[i]], base, width = 8, height = 6)
        saved <- saved + 1L
    }
    saved
}

.render_loo <- function(leaveoneout_results, n_snps, output_dir) {
    p_list <- tryCatch(mr_leaveoneout_plot(leaveoneout_results),
                       error = function(e) {
                           cat("    (leave-one-out plot failed: ",
                               conditionMessage(e), ")\n", sep = "")
                           NULL
                       })
    if (is.null(p_list)) return(0L)

    saved <- 0L
    h <- .plot_height_for_snps(n_snps)
    for (i in seq_along(p_list)) {
        p_list[[i]] <- .styled(p_list[[i]])
        suffix <- if (length(p_list) > 1) paste0("_", i) else ""
        base   <- file.path(output_dir,
                            paste0("mr_leaveoneout_plot", suffix, ".png"))
        .export_plot(p_list[[i]], base, width = 9, height = h)
        saved <- saved + 1L
    }
    saved
}
