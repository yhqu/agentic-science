# =============================================================================
# Multi-omics integration: MOFA+ visualizations
# -----------------------------------------------------------------------------
# Generates seven publication-quality plots from a trained MOFA model:
#   1. Variance explained per factor per view  (signature MOFA heatmap)
#   2. Total variance explained per view       (bar chart)
#   3. Factor scatter (Factor1 vs Factor2)
#   4. Factor-factor correlation tile plot
#   5. Top feature weights per factor (faceted bar)
#   6. ComplexHeatmap of factors x samples
#   7. Factor scores by clinical variable (box+jitter)
#
# Each figure is saved as PNG (always) and SVG (best effort).
#
# Inputs : trained MOFA model
# Outputs: PNG + SVG files in `output_dir`
# Example: source("scripts/mofa_plots.R")
#          generate_all_plots(model, output_dir = "mofa_results")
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


.load_plot_packages <- function() {
    for (p in c("ggplot2", "ggprism", "reshape2", "RColorBrewer", "circlize"))
        .install_if_missing(p)
    for (p in c("ComplexHeatmap", "MOFA2"))
        .install_if_missing(p, bioc = TRUE)

    library(ggplot2)
    library(ggprism)
    library(reshape2)
    library(RColorBrewer)
    library(ComplexHeatmap)
    library(circlize)
    library(MOFA2)
    library(grid)
}


# ---- save helpers ------------------------------------------------------------

.save_ggplot <- function(plot_obj, base_name, output_dir,
                         width = 8, height = 6, dpi = 300) {
    png_path <- file.path(output_dir, paste0(base_name, ".png"))
    svg_path <- file.path(output_dir, paste0(base_name, ".svg"))

    ggsave(png_path, plot = plot_obj, width = width, height = height,
           dpi = dpi, device = "png")
    cat(sprintf("   Saved: %s\n", png_path))

    tryCatch({
        ggsave(svg_path, plot = plot_obj, width = width, height = height,
               device = "svg")
        cat(sprintf("   Saved: %s\n", svg_path))
    }, error = function(e) {
        tryCatch({
            grDevices::svg(svg_path, width = width, height = height)
            print(plot_obj)
            grDevices::dev.off()
            cat(sprintf("   Saved: %s\n", svg_path))
        }, error = function(e2) {
            cat("   (SVG export failed)\n")
        })
    })
}


.save_heatmap <- function(ht, base_name, output_dir,
                          width = 10, height = 8) {
    png_path <- file.path(output_dir, paste0(base_name, ".png"))
    svg_path <- file.path(output_dir, paste0(base_name, ".svg"))

    grDevices::png(png_path, width = width, height = height,
                   units = "in", res = 300)
    ComplexHeatmap::draw(ht)
    grDevices::dev.off()
    cat(sprintf("   Saved: %s\n", png_path))

    tryCatch({
        grDevices::svg(svg_path, width = width, height = height)
        ComplexHeatmap::draw(ht)
        grDevices::dev.off()
        cat(sprintf("   Saved: %s\n", svg_path))
    }, error = function(e) {
        cat("   (SVG export failed for heatmap)\n")
    })
}


# ---- individual plots --------------------------------------------------------

.plot_variance_per_factor <- function(model, output_dir) {
    cat("\n1. Variance explained per factor per view ...\n")
    r2 <- get_variance_explained(model)
    mat <- r2$r2_per_factor[[1L]]

    df <- melt(mat)
    colnames(df) <- c("Factor", "View", "R2")
    df$Factor <- factor(df$Factor, levels = rev(rownames(mat)))

    p <- ggplot(df, aes(x = View, y = Factor, fill = R2)) +
        geom_tile(color = "white", linewidth = 0.5) +
        geom_text(aes(label = sprintf("%.1f", R2)), size = 3) +
        scale_fill_gradient2(low      = "white",
                             mid      = "#74ADD1",
                             high     = "#313695",
                             midpoint = max(df$R2) / 2,
                             name     = "Variance\nexplained (%)") +
        theme_prism(base_size = 12) +
        theme(plot.title  = element_text(hjust = 0.5, face = "bold", size = 14),
              axis.text.x = element_text(angle = 45, hjust = 1),
              axis.title  = element_blank(),
              panel.grid  = element_blank()) +
        labs(title = "Variance Explained Per Factor Per View")

    .save_ggplot(p, "mofa_variance_per_factor", output_dir, width = 8, height = 7)
}


.plot_total_variance <- function(model, output_dir) {
    cat("2. Total variance explained per view ...\n")
    r2_total <- get_variance_explained(model)$r2_total[[1L]]
    df <- data.frame(View = names(r2_total),
                     R2   = as.numeric(r2_total),
                     stringsAsFactors = FALSE)
    df$View <- factor(df$View, levels = df$View[order(df$R2, decreasing = TRUE)])

    p <- ggplot(df, aes(x = View, y = R2, fill = View)) +
        geom_col(width = 0.7) +
        geom_text(aes(label = sprintf("%.1f%%", R2)),
                  vjust = -0.5, size = 4) +
        scale_fill_brewer(palette = "Set2", guide = "none") +
        scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
        theme_prism(base_size = 12) +
        theme(plot.title  = element_text(hjust = 0.5, face = "bold", size = 14),
              axis.text.x = element_text(angle = 45, hjust = 1)) +
        labs(title = "Total Variance Explained by MOFA Model",
             x = NULL, y = "Variance Explained (%)")

    .save_ggplot(p, "mofa_total_variance", output_dir, width = 7, height = 6)
}


.plot_factor_scatter <- function(model, output_dir) {
    cat("3. Factor scatter (Factor1 vs Factor2) ...\n")
    factors_long <- get_factors(model, as.data.frame = TRUE)
    factors_wide <- reshape2::dcast(factors_long, sample ~ factor,
                                     value.var = "value")

    meta     <- tryCatch(samples_metadata(model), error = function(e) NULL)
    has_ighv <- !is.null(meta) && "IGHV" %in% colnames(meta)

    if (has_ighv) {
        factors_wide <- merge(factors_wide,
                              meta[, c("sample", "IGHV"), drop = FALSE],
                              by = "sample", all.x = TRUE)
        factors_wide$IGHV <- factor(factors_wide$IGHV,
                                    levels = c("0", "1"),
                                    labels = c("Unmutated", "Mutated"))

        p <- ggplot(factors_wide,
                    aes(x = Factor1, y = Factor2, color = IGHV)) +
            geom_point(size = 2.5, alpha = 0.8) +
            scale_color_manual(values = c("Unmutated" = "#E74C3C",
                                          "Mutated"   = "#3498DB"),
                               na.value = "grey70",
                               name = "IGHV Status") +
            labs(title = "MOFA Factors Colored by IGHV Status",
                 x = "Factor 1", y = "Factor 2")
    } else {
        p <- ggplot(factors_wide, aes(x = Factor1, y = Factor2)) +
            geom_point(size = 2.5, alpha = 0.8, color = "#3498DB") +
            labs(title = "MOFA Factor 1 vs Factor 2",
                 x = "Factor 1", y = "Factor 2")
    }

    p <- p + theme_prism(base_size = 12) +
        theme(plot.title      = element_text(hjust = 0.5, face = "bold", size = 14),
              legend.position = "right")

    .save_ggplot(p, "mofa_factor_scatter", output_dir, width = 8, height = 6)
}


.plot_factor_correlation <- function(model, output_dir) {
    cat("4. Factor-factor correlation ...\n")
    factors <- get_factors(model)[[1L]]
    cor_mat <- cor(factors, use = "pairwise.complete.obs")

    df <- melt(cor_mat)
    colnames(df) <- c("Factor1", "Factor2", "Correlation")

    p <- ggplot(df, aes(x = Factor1, y = Factor2, fill = Correlation)) +
        geom_tile(color = "white", linewidth = 0.3) +
        geom_text(aes(label = sprintf("%.2f", Correlation)), size = 2.5) +
        scale_fill_gradient2(low  = "#D73027", mid = "white", high = "#4575B4",
                             midpoint = 0, limits = c(-1, 1),
                             name = "Pearson r") +
        theme_prism(base_size = 12) +
        theme(plot.title  = element_text(hjust = 0.5, face = "bold", size = 14),
              axis.text.x = element_text(angle = 45, hjust = 1),
              axis.title  = element_blank(),
              panel.grid  = element_blank()) +
        labs(title = "Factor-Factor Correlation Matrix")

    .save_ggplot(p, "mofa_factor_correlation", output_dir,
                 width = 8, height = 7)
}


.plot_top_weights <- function(model, output_dir, n_top = 10) {
    cat("5. Top feature weights per factor ...\n")
    weights <- get_weights(model, as.data.frame = TRUE)

    r2_mat <- get_variance_explained(model)$r2_per_factor[[1L]]
    importance <- apply(r2_mat, 1, sum)
    top_factors <- names(sort(importance, decreasing = TRUE))[
        seq_len(min(4L, length(importance)))]

    sub <- weights[weights$factor %in% top_factors, ]
    rows <- list()
    for (f in top_factors) {
        for (v in unique(sub$view)) {
            s <- sub[sub$factor == f & sub$view == v, ]
            s <- s[order(abs(s$value), decreasing = TRUE), ]
            if (nrow(s) > 0L) rows[[paste(f, v)]] <- head(s, n_top)
        }
    }
    top_df <- do.call(rbind, rows)

    if (is.null(top_df) || nrow(top_df) == 0L) {
        cat("   (no weights to plot)\n")
        return(invisible(NULL))
    }

    top_df$feature_short <- substr(top_df$feature, 1L, 20L)
    top_df$direction     <- ifelse(top_df$value > 0, "Positive", "Negative")

    p <- ggplot(top_df,
                aes(x = reorder(feature_short, abs(value)),
                    y = value, fill = direction)) +
        geom_col() +
        coord_flip() +
        facet_wrap(~ factor + view, scales = "free", ncol = 2) +
        scale_fill_manual(values = c("Positive" = "#E74C3C",
                                     "Negative" = "#3498DB"),
                          name = "Direction") +
        theme_prism(base_size = 10) +
        theme(plot.title  = element_text(hjust = 0.5, face = "bold", size = 14),
              strip.text  = element_text(size = 9),
              axis.text.y = element_text(size = 7)) +
        labs(title = "Top Feature Weights Per Factor",
             x = NULL, y = "Weight")

    n_panels <- length(unique(paste(top_df$factor, top_df$view)))
    h <- max(8L, ceiling(n_panels / 2L) * 4L)
    .save_ggplot(p, "mofa_top_weights", output_dir, width = 12, height = h)
}


.plot_factor_heatmap <- function(model, output_dir) {
    cat("6. Factor heatmap (samples x factors) ...\n")
    factors <- get_factors(model)[[1L]]
    factors_z <- scale(factors)

    col_fun <- colorRamp2(c(-3, 0, 3),
                          c("#4575B4", "white", "#D73027"))

    ha <- NULL
    meta <- tryCatch(samples_metadata(model), error = function(e) NULL)
    if (!is.null(meta) && nrow(meta) > 0L) {
        ann_cols <- list()
        if ("IGHV"   %in% colnames(meta))
            ann_cols[["IGHV"]]   <- c("0" = "#E74C3C", "1" = "#3498DB")
        if ("Gender" %in% colnames(meta))
            ann_cols[["Gender"]] <- c("m" = "#66C2A5", "f" = "#FC8D62")

        common <- intersect(rownames(factors_z), meta$sample)
        if (length(common) > 0L) {
            meta_a <- meta[match(common, meta$sample), , drop = FALSE]
            factors_z <- factors_z[common, , drop = FALSE]

            ann_df <- data.frame(row.names = common)
            if ("IGHV"   %in% colnames(meta_a)) ann_df$IGHV   <- as.character(meta_a$IGHV)
            if ("Gender" %in% colnames(meta_a)) ann_df$Gender <- as.character(meta_a$Gender)
            if (ncol(ann_df) > 0L) {
                ha <- HeatmapAnnotation(df = ann_df,
                                        col = ann_cols,
                                        show_annotation_name = TRUE)
            }
        }
    }

    ht <- Heatmap(
        t(factors_z),
        name = "Z-score",
        col  = col_fun,
        top_annotation = ha,
        cluster_rows    = FALSE,
        cluster_columns = TRUE,
        show_column_names = FALSE,
        row_names_gp      = gpar(fontsize = 10),
        column_title      = "MOFA Factor Values Across Samples",
        column_title_gp   = gpar(fontsize = 14, fontface = "bold"),
        heatmap_legend_param = list(title = "Factor\nZ-score")
    )

    .save_heatmap(ht, "mofa_factor_heatmap", output_dir,
                  width = 12, height = 6)
}


.plot_factor_clinical <- function(model, output_dir) {
    cat("7. Factor-clinical variable associations ...\n")
    meta <- tryCatch(samples_metadata(model), error = function(e) NULL)
    if (is.null(meta) || nrow(meta) == 0L) {
        cat("   (skipped: no sample metadata available)\n")
        return(invisible(NULL))
    }

    factors_long <- get_factors(model, as.data.frame = TRUE)
    factors_wide <- reshape2::dcast(factors_long, sample ~ factor,
                                     value.var = "value")
    merged <- merge(factors_wide, meta, by = "sample", all.x = TRUE)

    clinical_vars <- character(0)
    for (col in colnames(meta)) {
        if (col %in% c("sample", "group")) next
        vals <- meta[[col]][!is.na(meta[[col]])]
        n_uniq <- length(unique(vals))
        if (n_uniq >= 2L && n_uniq <= 5L)
            clinical_vars <- c(clinical_vars, col)
    }
    if (length(clinical_vars) == 0L) {
        cat("   (skipped: no suitable categorical clinical variables)\n")
        return(invisible(NULL))
    }

    preferred  <- c("IGHV", "trisomy12")
    pref_match <- intersect(preferred, clinical_vars)
    if (length(pref_match) > 0L)
        clinical_vars <- c(pref_match, setdiff(clinical_vars, pref_match))
    clin_var <- clinical_vars[1L]

    r2_mat      <- get_variance_explained(model)$r2_per_factor[[1L]]
    importance  <- apply(r2_mat, 1, sum)
    top_factors <- names(sort(importance, decreasing = TRUE))[
        seq_len(min(3L, length(importance)))]

    rows <- list()
    for (f in top_factors) {
        if (!(f %in% colnames(merged))) next
        rows[[f]] <- data.frame(
            sample   = merged$sample,
            Factor   = f,
            Value    = merged[[f]],
            Clinical = as.factor(merged[[clin_var]]),
            stringsAsFactors = FALSE
        )
    }
    plot_df <- do.call(rbind, rows)
    plot_df <- plot_df[!is.na(plot_df$Clinical), ]
    if (nrow(plot_df) == 0L) {
        cat("   (skipped: no data after filtering)\n")
        return(invisible(NULL))
    }

    p <- ggplot(plot_df, aes(x = Clinical, y = Value, fill = Clinical)) +
        geom_boxplot(alpha = 0.7, outlier.shape = NA) +
        geom_jitter(width = 0.2, size = 1, alpha = 0.5) +
        facet_wrap(~ Factor, scales = "free_y", ncol = 3) +
        scale_fill_brewer(palette = "Set2", guide = "none") +
        theme_prism(base_size = 12) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
              strip.text = element_text(size = 11)) +
        labs(title = sprintf("Factor Values by %s", clin_var),
             x = clin_var, y = "Factor Value")

    .save_ggplot(p, "mofa_factor_clinical", output_dir, width = 12, height = 5)
}


# ---- main entry point --------------------------------------------------------

#' Generate all MOFA visualizations
#'
#' @param model Trained MOFA model.
#' @param output_dir Directory for PNG + SVG output (created if missing).
generate_all_plots <- function(model, output_dir = "mofa_results") {
    cat("\n=== Generating MOFA visualizations ===\n")

    .load_plot_packages()
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

    .plot_variance_per_factor(model, output_dir)
    .plot_total_variance(model, output_dir)
    .plot_factor_scatter(model, output_dir)
    .plot_factor_correlation(model, output_dir)
    .plot_top_weights(model, output_dir)
    .plot_factor_heatmap(model, output_dir)
    .plot_factor_clinical(model, output_dir)

    pngs <- list.files(output_dir, pattern = "mofa_.*\\.png$")
    svgs <- list.files(output_dir, pattern = "mofa_.*\\.svg$")
    cat(sprintf("\n  Generated: %d PNG, %d SVG\n", length(pngs), length(svgs)))
    cat("\n✓ All plots generated successfully!\n\n")
}
