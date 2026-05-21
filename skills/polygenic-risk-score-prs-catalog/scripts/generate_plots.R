# ============================================================================
# PRS — visualisations (per-trait + dashboard)
# ----------------------------------------------------------------------------
# Public function:
#   generate_all_plots(all_results, output_dir = "results")
#
# Also exposes lower-level helpers:
#   plot_trait_distribution(scores, trait_name, output_dir)
#   plot_trait_population(scores, trait_name, output_dir)
#   plot_correlation_heatmap(cor_matrix, output_dir)
#   plot_composite_risk(combined_scores, output_dir)
#   plot_population_heatmap(combined_scores, output_dir)
# ============================================================================

suppressPackageStartupMessages({
    library(ggplot2)
    library(ggprism)
    library(dplyr)
})

if (requireNamespace("svglite", quietly = TRUE)) library(svglite)

# --- shared style ---------------------------------------------------------

.SUPER_POP_COLORS <- c(
    AFR = "#E74C3C",
    AMR = "#F39C12",
    EAS = "#2ECC71",
    EUR = "#3498DB",
    SAS = "#9B59B6"
)

.styled_title <- function() {
    theme(
        plot.title    = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5, size = 10,
                                     color = "gray40")
    )
}

# --- save a plot in PNG + SVG ---------------------------------------------

.save_plot <- function(plot, base_path, width = 8, height = 6, dpi = 300) {
    png_path <- sub("\\.(png|svg)$", ".png", base_path)
    ggsave(png_path, plot = plot, width = width, height = height,
           dpi = dpi, device = "png")
    cat("    -> ", png_path, "\n", sep = "")

    svg_path <- sub("\\.(png|svg)$", ".svg", base_path)
    ok <- tryCatch({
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
    if (ok) cat("    -> ", svg_path, "\n", sep = "")
    else    cat("    (SVG export failed, PNG retained)\n")
}

# --- per-trait: distribution ----------------------------------------------

plot_trait_distribution <- function(scores, trait_name,
                                    output_dir = "results") {
    p <- ggplot(scores, aes(x = prs_zscore)) +
        geom_histogram(aes(y = after_stat(density)),
                       bins = 30, fill = "#4A90D9",
                       color = "white", alpha = 0.8) +
        geom_density(color = "#2C3E50", linewidth = 0.8) +
        geom_vline(xintercept = 0, linetype = "dashed",
                   color = "#E67E22", linewidth = 0.8) +
        labs(
            title    = paste(trait_name, "- PRS distribution"),
            subtitle = paste(nrow(scores),
                             "individuals from 1000 Genomes Phase 3"),
            x = "PRS (z-score)", y = "Density"
        ) +
        theme_prism(base_size = 12) +
        .styled_title()

    fname <- paste0("distribution_",
                    gsub(" ", "_", tolower(trait_name)), ".png")
    .save_plot(p, file.path(output_dir, fname), width = 8, height = 6)
    invisible(p)
}

# --- per-trait: by super-population ---------------------------------------

plot_trait_population <- function(scores, trait_name,
                                  output_dir = "results") {
    if (!"super_population" %in% names(scores) ||
        all(is.na(scores$super_population))) {
        cat("    skipped population plot (no labels)\n")
        return(invisible(NULL))
    }

    plot_df <- scores[!is.na(scores$super_population), ]
    pop_order <- plot_df %>%
        dplyr::group_by(super_population) %>%
        dplyr::summarise(mean_z = mean(prs_zscore), .groups = "drop") %>%
        dplyr::arrange(mean_z) %>%
        dplyr::pull(super_population)
    plot_df$super_population <- factor(plot_df$super_population,
                                       levels = pop_order)

    p <- ggplot(plot_df,
                aes(x = super_population, y = prs_zscore,
                    fill = super_population)) +
        geom_boxplot(outlier.shape = NA, alpha = 0.5, width = 0.6) +
        geom_jitter(aes(color = super_population), width = 0.2,
                    size = 0.6, alpha = 0.2) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
        scale_fill_manual(values = .SUPER_POP_COLORS) +
        scale_color_manual(values = .SUPER_POP_COLORS) +
        labs(
            title    = paste(trait_name, "- PRS by super-population"),
            subtitle = "1000 Genomes Phase 3 (5 super-populations)",
            x = "Super-population", y = "PRS (z-score)"
        ) +
        theme_prism(base_size = 12) +
        .styled_title() +
        theme(legend.position = "none")

    fname <- paste0("population_",
                    gsub(" ", "_", tolower(trait_name)), ".png")
    .save_plot(p, file.path(output_dir, fname), width = 8, height = 6)
    invisible(p)
}

# --- dashboard: correlation heatmap ---------------------------------------

plot_correlation_heatmap <- function(cor_matrix, output_dir = "results") {
    cat("  [dashboard] correlation heatmap\n")
    traits <- rownames(cor_matrix)
    cor_df <- expand.grid(Trait1 = traits, Trait2 = traits,
                          stringsAsFactors = FALSE)
    cor_df$r     <- as.vector(cor_matrix)
    cor_df$label <- sprintf("%.2f", cor_df$r)
    cor_df$Trait1 <- factor(cor_df$Trait1, levels = traits)
    cor_df$Trait2 <- factor(cor_df$Trait2, levels = rev(traits))

    p <- ggplot(cor_df, aes(x = Trait1, y = Trait2, fill = r)) +
        geom_tile(color = "white", linewidth = 1) +
        geom_text(aes(label = label), size = 5, fontface = "bold") +
        scale_fill_gradient2(low = "#3498DB", mid = "white",
                             high = "#E74C3C",
                             midpoint = 0, limits = c(-1, 1),
                             name = "Pearson r") +
        labs(
            title    = "PRS correlation across cardiometabolic traits",
            subtitle = "Pearson correlation of PRS z-scores",
            x = "", y = ""
        ) +
        theme_prism(base_size = 12) +
        .styled_title() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
              axis.text.y = element_text(size = 12),
              panel.grid  = element_blank())

    .save_plot(p, file.path(output_dir, "dashboard_correlation_matrix.png"),
               width = 8, height = 7)
    invisible(p)
}

# --- dashboard: composite risk -------------------------------------------

plot_composite_risk <- function(combined_scores, output_dir = "results") {
    cat("  [dashboard] composite risk distribution\n")

    if ("super_population" %in% names(combined_scores)) {
        plot_df <- combined_scores[!is.na(combined_scores$super_population), ]
        p <- ggplot(plot_df, aes(x = composite_risk,
                                  fill = super_population)) +
            geom_density(alpha = 0.4, linewidth = 0.6) +
            geom_vline(xintercept = 0, linetype = "dashed",
                       color = "gray50") +
            scale_fill_manual(values = .SUPER_POP_COLORS) +
            labs(
                title    = "Composite cardiometabolic risk score",
                subtitle = "Mean PRS z across all traits, by super-population",
                x = "Composite risk (mean z)", y = "Density",
                fill = "Population"
            ) +
            theme_prism(base_size = 12) +
            .styled_title() +
            theme(legend.position = "right")
    } else {
        p <- ggplot(combined_scores, aes(x = composite_risk)) +
            geom_histogram(aes(y = after_stat(density)),
                           bins = 30, fill = "#4A90D9",
                           color = "white", alpha = 0.8) +
            geom_density(color = "#2C3E50", linewidth = 0.8) +
            geom_vline(xintercept = 0, linetype = "dashed",
                       color = "gray50") +
            labs(
                title    = "Composite cardiometabolic risk score",
                subtitle = "Mean PRS z across all traits",
                x = "Composite risk (mean z)", y = "Density"
            ) +
            theme_prism(base_size = 12) +
            .styled_title()
    }

    .save_plot(p, file.path(output_dir, "dashboard_composite_risk.png"),
               width = 10, height = 6)
    invisible(p)
}

# --- dashboard: population x trait heatmap --------------------------------

plot_population_heatmap <- function(combined_scores,
                                    output_dir = "results") {
    cat("  [dashboard] population x trait heatmap\n")
    if (!"super_population" %in% names(combined_scores)) {
        cat("    skipped (no population labels)\n")
        return(invisible(NULL))
    }

    prs_cols     <- grep("^prs_", names(combined_scores), value = TRUE)
    trait_labels <- sub("^prs_", "", prs_cols)

    plot_df <- combined_scores[!is.na(combined_scores$super_population), ]

    rows <- lapply(seq_along(prs_cols), function(i) {
        plot_df %>%
            dplyr::group_by(super_population) %>%
            dplyr::summarise(
                mean_z = mean(.data[[prs_cols[i]]], na.rm = TRUE),
                .groups = "drop") %>%
            dplyr::mutate(trait = trait_labels[i])
    })
    heatmap_df <- do.call(rbind, rows)
    heatmap_df$label <- sprintf("%+.2f", heatmap_df$mean_z)

    p <- ggplot(heatmap_df,
                aes(x = trait, y = super_population, fill = mean_z)) +
        geom_tile(color = "white", linewidth = 1) +
        geom_text(aes(label = label), size = 4.5, fontface = "bold") +
        scale_fill_gradient2(low = "#3498DB", mid = "white",
                             high = "#E74C3C", midpoint = 0,
                             name = "Mean PRS (z)") +
        labs(
            title    = "Mean PRS by super-population and trait",
            subtitle = "Population-stratified cardiometabolic risk profile",
            x = "Trait", y = "Super-population"
        ) +
        theme_prism(base_size = 12) +
        .styled_title() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
              axis.text.y = element_text(size = 12),
              panel.grid  = element_blank())

    .save_plot(p, file.path(output_dir, "dashboard_population_heatmap.png"),
               width = 10, height = 7)
    invisible(p)
}

# --- orchestrator ---------------------------------------------------------

#' Generate every per-trait and dashboard plot for a scored cohort.
#'
#' @param all_results Output of score_traits.R.
#' @param output_dir  Output directory (default "results").
generate_all_plots <- function(all_results, output_dir = "results") {
    cat("\n=== Generating multi-trait PRS plots ===\n\n")
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

    for (trait_name in all_results$trait_names) {
        cat("  [", trait_name, "] per-trait plots\n", sep = "")
        scores <- all_results$per_trait[[trait_name]]
        plot_trait_distribution(scores, trait_name, output_dir)
        plot_trait_population(scores,   trait_name, output_dir)
        cat("\n")
    }

    cat("  === Dashboard plots ===\n\n")
    plot_correlation_heatmap(all_results$cor_matrix,    output_dir)
    plot_composite_risk(    all_results$combined_scores, output_dir)
    plot_population_heatmap(all_results$combined_scores, output_dir)

    n_per_trait <- all_results$n_traits * 2L
    cat("\n✓ All plots generated successfully! (",
        n_per_trait, " per-trait + 3 dashboard, PNG + SVG)\n", sep = "")
}
