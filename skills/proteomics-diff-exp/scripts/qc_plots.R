# qc_plots.R
# Publication-quality QC + results plots for the limma+DEqMS workflow.
#
# Entry point:
#   generate_all_plots(fit_deqms, deqms_results, protein_matrix, metadata,
#                       output_dir = "results", raw_matrix = NULL)
#
# Every plot is saved as PNG (always) and SVG (graceful fallback via base svg()).

suppressPackageStartupMessages({
    library(ggplot2)
    library(ggprism)
    library(ggrepel)
    library(ComplexHeatmap)
    library(circlize)
})

.has_svglite <- requireNamespace("svglite", quietly = TRUE)
if (.has_svglite) suppressPackageStartupMessages(library(svglite))

.save_ggplot <- function(plot, base_path, width = 8, height = 6, dpi = 300) {
    png_path <- sub("\\.(svg|png)$", ".png", base_path)
    ggsave(png_path, plot = plot, width = width, height = height, dpi = dpi, device = "png")
    cat(sprintf("   Saved: %s\n", png_path))

    svg_path <- sub("\\.(svg|png)$", ".svg", base_path)
    saved <- tryCatch({
        ggsave(svg_path, plot = plot, width = width, height = height, device = "svg")
        TRUE
    }, error = function(e) FALSE)
    if (!saved) {
        saved <- tryCatch({
            grDevices::svg(svg_path, width = width, height = height)
            print(plot); grDevices::dev.off()
            TRUE
        }, error = function(e2) FALSE)
    }
    if (saved) cat(sprintf("   Saved: %s\n", svg_path)) else cat("   (SVG export skipped)\n")
}

.save_heatmap <- function(ht, base_path, width = 10, height = 8, dpi = 300) {
    png_path <- sub("\\.(svg|png)$", ".png", base_path)
    grDevices::png(png_path, width = width, height = height, units = "in", res = dpi)
    ComplexHeatmap::draw(ht); grDevices::dev.off()
    cat(sprintf("   Saved: %s\n", png_path))

    svg_path <- sub("\\.(svg|png)$", ".svg", base_path)
    saved <- tryCatch({
        grDevices::svg(svg_path, width = width, height = height)
        ComplexHeatmap::draw(ht); grDevices::dev.off()
        TRUE
    }, error = function(e) FALSE)
    if (saved) cat(sprintf("   Saved: %s\n", svg_path)) else cat("   (SVG export skipped)\n")
}

.cond_palette <- function(levels_) {
    pool <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3",
              "#FF7F00", "#FFFF33", "#A65628", "#F781BF")
    setNames(pool[seq_along(levels_)], levels_)
}

#' Distribution boxplot before vs. after normalization
plot_intensity_distribution <- function(raw_matrix, norm_matrix, metadata,
                                        output_dir = "results",
                                        width = 10, height = 6) {
    cat("\n   Plotting intensity distributions...\n")
    long_raw <- data.frame(
        sample    = rep(colnames(raw_matrix), each = nrow(raw_matrix)),
        intensity = as.vector(raw_matrix),
        stage     = "Before normalization"
    )
    long_norm <- data.frame(
        sample    = rep(colnames(norm_matrix), each = nrow(norm_matrix)),
        intensity = as.vector(norm_matrix),
        stage     = "After normalization"
    )
    df <- rbind(long_raw, long_norm)
    df$stage     <- factor(df$stage, levels = c("Before normalization", "After normalization"))
    df$condition <- metadata[df$sample, "condition"]

    p <- ggplot(df, aes(x = sample, y = intensity, fill = condition)) +
        geom_boxplot(outlier.size = 0.5, alpha = 0.7) +
        facet_wrap(~stage, scales = "free_y") +
        scale_fill_manual(values = .cond_palette(levels(metadata$condition))) +
        theme_prism(base_size = 12) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
              plot.title  = element_text(hjust = 0.5, face = "bold", size = 14),
              strip.text  = element_text(face = "bold", size = 12)) +
        labs(title = "Protein Intensity Distribution",
             x = "Sample", y = "Log2 intensity", fill = "Condition")

    .save_ggplot(p, file.path(output_dir, "intensity_distribution.png"),
                 width = width, height = height)
}

#' Missing-value pattern heatmap (top 200 sparse proteins)
plot_missing_values <- function(intensity_matrix, metadata,
                                output_dir = "results",
                                width = 10, height = 8) {
    cat("\n   Plotting missing value pattern...\n")
    pres <- ifelse(is.na(intensity_matrix), 0L, 1L)
    has_missing <- rowSums(pres == 0L) > 0L
    if (!any(has_missing)) {
        cat("   No missing values to display.\n")
        return(invisible(NULL))
    }
    rank_by_missing <- order(rowSums(pres == 0L), decreasing = TRUE)
    pick <- head(rank_by_missing, min(200, sum(has_missing)))
    mat <- pres[pick, , drop = FALSE]

    pal <- .cond_palette(levels(metadata$condition))
    col_anno <- ComplexHeatmap::HeatmapAnnotation(
        Condition = metadata[colnames(mat), "condition"],
        col = list(Condition = pal),
        annotation_name_side = "left"
    )
    col_fun <- circlize::colorRamp2(c(0, 1), c("#2C3E50", "#ECF0F1"))
    ht <- ComplexHeatmap::Heatmap(
        mat, name = "Present", col = col_fun,
        top_annotation = col_anno,
        show_row_names = FALSE, cluster_rows = TRUE, cluster_columns = TRUE,
        column_title = "Missing value pattern",
        column_title_gp = grid::gpar(fontsize = 14, fontface = "bold"),
        heatmap_legend_param = list(labels = c("Missing", "Present"), at = c(0, 1))
    )
    .save_heatmap(ht, file.path(output_dir, "missing_values_heatmap.png"),
                  width = width, height = height)
}

#' PCA on complete cases, samples coloured by condition
plot_pca <- function(protein_matrix, metadata,
                     output_dir = "results", label_samples = TRUE,
                     width = 8, height = 6) {
    cat("\n   Plotting PCA...\n")
    mat <- protein_matrix[complete.cases(protein_matrix), ]
    pca <- prcomp(t(mat), center = TRUE, scale. = TRUE)
    df <- data.frame(
        PC1       = pca$x[, 1],
        PC2       = pca$x[, 2],
        sample    = rownames(pca$x),
        condition = metadata[rownames(pca$x), "condition"]
    )
    pve <- summary(pca)$importance[2, 1:2] * 100

    p <- ggplot(df, aes(PC1, PC2, color = condition)) +
        geom_point(size = 4, alpha = 0.85) +
        scale_color_manual(values = .cond_palette(levels(metadata$condition))) +
        theme_prism(base_size = 12) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14)) +
        labs(title = "PCA of protein abundances",
             x = sprintf("PC1 (%.1f%% var)", pve[1]),
             y = sprintf("PC2 (%.1f%% var)", pve[2]),
             color = "Condition")
    if (label_samples) {
        p <- p + geom_text_repel(aes(label = sample), size = 3, max.overlaps = 20)
    }
    .save_ggplot(p, file.path(output_dir, "pca_plot.png"),
                 width = width, height = height)
}

#' Sample-vs-sample Pearson correlation heatmap
plot_sample_correlation <- function(protein_matrix, metadata,
                                    output_dir = "results",
                                    width = 8, height = 7) {
    cat("\n   Plotting sample correlation heatmap...\n")
    mat <- protein_matrix[complete.cases(protein_matrix), ]
    cor_mat <- cor(mat, use = "pairwise.complete.obs")

    pal <- .cond_palette(levels(metadata$condition))
    col_anno <- ComplexHeatmap::HeatmapAnnotation(
        Condition = metadata[colnames(cor_mat), "condition"],
        col = list(Condition = pal),
        annotation_name_side = "left"
    )
    col_fun <- circlize::colorRamp2(
        c(min(cor_mat), mean(c(min(cor_mat), 1)), 1),
        c("#2166AC", "#F7F7F7", "#B2182B")
    )
    ht <- ComplexHeatmap::Heatmap(
        cor_mat, name = "Correlation", col = col_fun,
        top_annotation = col_anno,
        column_title = "Sample correlation (Pearson)",
        column_title_gp = grid::gpar(fontsize = 14, fontface = "bold"),
        row_names_gp = grid::gpar(fontsize = 8),
        column_names_gp = grid::gpar(fontsize = 8),
        cell_fun = function(j, i, x, y, w, h, fill) {
            grid::grid.text(sprintf("%.2f", cor_mat[i, j]), x, y,
                            gp = grid::gpar(fontsize = 7))
        }
    )
    .save_heatmap(ht, file.path(output_dir, "sample_correlation_heatmap.png"),
                  width = width, height = height)
}

#' Volcano plot using DEqMS-adjusted p-values
plot_volcano <- function(deqms_results, output_dir = "results",
                         alpha = 0.05, lfc_threshold = 0.58, label_top = 10,
                         width = 8, height = 6) {
    cat("\n   Plotting volcano plot...\n")
    df <- deqms_results
    df$neg_log10_p <- -log10(df$sca.adj.pval)
    df$status <- factor(
        ifelse(df$sca.adj.pval < alpha & df$logFC >  lfc_threshold, "Up",
        ifelse(df$sca.adj.pval < alpha & df$logFC < -lfc_threshold, "Down",
               "Not significant")),
        levels = c("Up", "Down", "Not significant")
    )
    top_hits <- head(df[df$status != "Not significant", ][order(df[df$status != "Not significant", ]$sca.adj.pval), ], label_top)

    p <- ggplot(df, aes(logFC, neg_log10_p, color = status)) +
        geom_point(alpha = 0.5, size = 1.5) +
        scale_color_manual(values = c(Up = "#E41A1C", Down = "#377EB8",
                                       `Not significant` = "#999999")) +
        geom_hline(yintercept = -log10(alpha), linetype = "dashed", color = "grey40") +
        geom_vline(xintercept = c(-lfc_threshold, lfc_threshold),
                   linetype = "dashed", color = "grey40") +
        theme_prism(base_size = 12) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14)) +
        labs(title = "Volcano plot (DEqMS)",
             x = "Log2 fold change",
             y = "-Log10 DEqMS adj. p-value",
             color = "Significance")
    if (nrow(top_hits) > 0L) {
        p <- p + geom_text_repel(data = top_hits, aes(label = protein),
                                 size = 3, max.overlaps = 20,
                                 color = "black", fontface = "italic")
    }
    .save_ggplot(p, file.path(output_dir, "volcano_plot.png"),
                 width = width, height = height)
}

#' MA-style plot of logFC vs. average expression
plot_ma <- function(deqms_results, output_dir = "results",
                    alpha = 0.05, label_top = 10,
                    width = 8, height = 6) {
    cat("\n   Plotting MA plot...\n")
    df <- deqms_results
    df$significant <- df$sca.adj.pval < alpha
    top_hits <- head(df[df$significant & !is.na(df$significant), ], label_top)

    p <- ggplot(df, aes(AveExpr, logFC, color = significant)) +
        geom_point(alpha = 0.5, size = 1.5) +
        scale_color_manual(values = c(`TRUE` = "#E41A1C", `FALSE` = "#999999"),
                           labels  = c(`TRUE` = "Significant", `FALSE` = "Not significant")) +
        geom_hline(yintercept = 0, linetype = "solid", color = "grey40") +
        theme_prism(base_size = 12) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14)) +
        labs(title = "MA plot (DEqMS)", x = "Average log2 expression",
             y = "Log2 fold change", color = "")
    if (nrow(top_hits) > 0L) {
        p <- p + geom_text_repel(data = top_hits, aes(label = protein),
                                 size = 3, max.overlaps = 20,
                                 color = "black", fontface = "italic")
    }
    .save_ggplot(p, file.path(output_dir, "ma_plot.png"),
                 width = width, height = height)
}

#' DEqMS variance vs PSM count (the "trend" diagnostic)
plot_variance_psm <- function(fit_deqms, output_dir = "results",
                              width = 8, height = 6) {
    cat("\n   Plotting variance vs PSM count...\n")
    df <- data.frame(
        psm_count    = fit_deqms$count,
        log_variance = log2(fit_deqms$sigma ^ 2)
    )
    df <- df[!is.na(df$psm_count) & !is.na(df$log_variance), ]
    capped <- pmin(df$psm_count, 20L)
    df$psm_bin <- factor(capped, levels = sort(unique(capped)))
    levels(df$psm_bin)[levels(df$psm_bin) == "20"] <- "20+"

    p <- ggplot(df, aes(psm_bin, log_variance)) +
        geom_boxplot(fill = "#377EB8", alpha = 0.6, outlier.size = 0.5) +
        theme_prism(base_size = 12) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
              axis.text.x = element_text(size = 8)) +
        labs(title = "Protein variance vs PSM count (DEqMS trend)",
             x = "PSM count", y = "Log2 variance")
    .save_ggplot(p, file.path(output_dir, "variance_psm_plot.png"),
                 width = width, height = height)
}

#' Run every plot in the suite
#' @export
generate_all_plots <- function(fit_deqms, deqms_results, protein_matrix,
                               metadata, output_dir = "results",
                               raw_matrix = NULL) {
    cat("\n=== Generating QC and results plots ===\n")
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

    if (!is.null(raw_matrix)) {
        plot_intensity_distribution(raw_matrix, protein_matrix, metadata,
                                    output_dir = output_dir)
    } else {
        cat("\n   Skipping intensity distribution (no raw_matrix provided)\n")
    }

    base_for_missing <- if (!is.null(raw_matrix)) raw_matrix else protein_matrix
    plot_missing_values(base_for_missing, metadata, output_dir = output_dir)
    plot_pca(protein_matrix, metadata, output_dir = output_dir)
    plot_sample_correlation(protein_matrix, metadata, output_dir = output_dir)
    plot_volcano(deqms_results, output_dir = output_dir)
    plot_ma(deqms_results, output_dir = output_dir)
    plot_variance_psm(fit_deqms, output_dir = output_dir)

    cat(sprintf("\nokay All plots generated successfully! (%s)\n\n", output_dir))
}
