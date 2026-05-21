# survival_plots.R
# Publication-quality plots for the survival pipeline.
#
# Entry point: generate_all_plots(result, output_dir = "results")
#
# Plots saved (PNG + SVG with graceful fallback):
#   km_overall, km_stratified, forest_plot, km_risk_groups,
#   schoenfeld_diagnostics, cumulative_hazard

suppressPackageStartupMessages({
    library(survival)
    library(ggplot2)
    library(ggprism)
})

.has_survminer <- requireNamespace("survminer", quietly = TRUE)
if (.has_survminer) suppressPackageStartupMessages(library(survminer))

.has_svglite <- requireNamespace("svglite", quietly = TRUE)
if (.has_svglite) suppressPackageStartupMessages(library(svglite))

.fit_surv <- function(formula, data) {
    do.call(survfit, list(formula = formula, data = data))
}

.save_plot <- function(plot, base_path,
                       width = 8, height = 6, dpi = 300,
                       is_survminer = FALSE) {
    png_path <- paste0(sub("\\.(svg|png)$", "", base_path), ".png")
    svg_path <- paste0(sub("\\.(svg|png)$", "", base_path), ".svg")

    if (is_survminer) {
        grDevices::png(png_path, width = width, height = height,
                       units = "in", res = dpi)
        print(plot); grDevices::dev.off()
        cat(sprintf("   Saved: %s\n", png_path))
        tryCatch({
            grDevices::svg(svg_path, width = width, height = height)
            print(plot); grDevices::dev.off()
            cat(sprintf("   Saved: %s\n", svg_path))
        }, error = function(e) cat("   (SVG export failed)\n"))
        return(invisible(NULL))
    }

    ggsave(png_path, plot = plot, width = width, height = height,
           dpi = dpi, device = "png")
    cat(sprintf("   Saved: %s\n", png_path))

    saved <- tryCatch({
        ggsave(svg_path, plot = plot, width = width, height = height,
               device = "svg")
        TRUE
    }, error = function(e) FALSE)
    if (!saved) {
        saved <- tryCatch({
            grDevices::svg(svg_path, width = width, height = height)
            print(plot); grDevices::dev.off()
            TRUE
        }, error = function(e) FALSE)
    }
    if (saved) cat(sprintf("   Saved: %s\n", svg_path)) else cat("   (SVG export skipped)\n")
}

generate_all_plots <- function(result, output_dir = "results") {
    cat("\n=== Generating survival plots ===\n\n")
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

    cat("1. Overall Kaplan-Meier...\n")
    .save_plot(plot_km_overall(result), file.path(output_dir, "km_overall"),
               width = 8, height = 7, is_survminer = .has_survminer)

    if (!is.null(result$km_strata)) {
        cat(sprintf("\n2. Kaplan-Meier by %s ...\n", result$strata_col))
        .save_plot(plot_km_stratified(result),
                   file.path(output_dir, "km_stratified"),
                   width = 10, height = 8, is_survminer = .has_survminer)
    } else {
        cat("\n2. Skipping stratified KM (no strata)\n")
    }

    cat("\n3. Forest plot of hazard ratios...\n")
    .save_plot(plot_forest(result$cox$coefficients),
               file.path(output_dir, "forest_plot"),
               width = 10,
               height = max(4, 0.6 * nrow(result$cox$coefficients) + 2))

    if (!is.null(result$km_risk)) {
        cat("\n4. Risk-group Kaplan-Meier...\n")
        .save_plot(plot_risk_groups(result),
                   file.path(output_dir, "km_risk_groups"),
                   width = 9, height = 7, is_survminer = .has_survminer)
    }

    cat("\n5. Schoenfeld residual diagnostics...\n")
    plot_diagnostics(result$ph_test, output_dir)

    cat("\n6. Cumulative hazard...\n")
    .save_plot(plot_cumulative_hazard(result),
               file.path(output_dir, "cumulative_hazard"))

    cat("\nokay All survival plots generated successfully!\n")
}

plot_km_overall <- function(result) {
    clinical <- result$clinical
    time_col <- result$time_col
    event_col <- result$event_col
    f <- as.formula(sprintf("Surv(%s, %s) ~ 1", time_col, event_col))
    fit <- .fit_surv(f, clinical)

    if (.has_survminer) {
        return(ggsurvplot(
            fit, data = clinical,
            risk.table = TRUE,
            risk.table.col = "strata",
            conf.int = TRUE,
            surv.median.line = "hv",
            palette = "#2E86C1",
            title = sprintf("Overall Survival - %s", result$dataset_name),
            xlab = "Time (years)", ylab = "Survival probability",
            ggtheme = theme_prism(base_size = 12),
            risk.table.y.text = FALSE,
            fontsize = 3.5
        ))
    }

    surv_data <- data.frame(time = fit$time, surv = fit$surv,
                            lower = fit$lower, upper = fit$upper)
    ggplot(surv_data, aes(time, surv)) +
        geom_step(color = "#2E86C1", linewidth = 1) +
        geom_ribbon(aes(ymin = lower, ymax = upper),
                    alpha = 0.2, fill = "#2E86C1", stat = "identity") +
        geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
        scale_y_continuous(labels = scales::percent_format(), limits = c(0, 1)) +
        labs(title = sprintf("Overall Survival - %s", result$dataset_name),
             x = "Time (years)", y = "Survival probability") +
        theme_prism(base_size = 12) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
}

plot_km_stratified <- function(result) {
    clinical   <- result$clinical
    time_col   <- result$time_col
    event_col  <- result$event_col
    strata_col <- result$strata_col

    strata_data <- clinical[!is.na(clinical[[strata_col]]), ]
    f <- as.formula(sprintf("Surv(%s, %s) ~ %s",
                            time_col, event_col, strata_col))
    fit <- .fit_surv(f, strata_data)
    lr <- survdiff(f, data = strata_data)
    lr_p <- 1 - pchisq(lr$chisq, length(lr$n) - 1)

    palette <- c("#E74C3C", "#2E86C1", "#27AE60", "#F39C12",
                 "#8E44AD", "#1ABC9C", "#D35400", "#34495E")[seq_len(length(lr$n))]

    if (.has_survminer) {
        return(ggsurvplot(
            fit, data = strata_data,
            risk.table = TRUE,
            pval = TRUE, pval.method = TRUE,
            conf.int = TRUE,
            palette = palette,
            title = sprintf("Survival by %s - %s", strata_col, result$dataset_name),
            xlab = "Time (years)", ylab = "Survival probability",
            legend.title = strata_col,
            ggtheme = theme_prism(base_size = 12),
            risk.table.y.text = FALSE,
            fontsize = 3.5
        ))
    }

    df <- .extract_surv_data(fit, strata_col)
    ggplot(df, aes(time, surv, color = strata)) +
        geom_step(linewidth = 1) +
        scale_color_manual(values = palette) +
        scale_y_continuous(labels = scales::percent_format(), limits = c(0, 1)) +
        labs(title = sprintf("Survival by %s - %s", strata_col, result$dataset_name),
             subtitle = sprintf("Log-rank p = %s", format.pval(lr_p, digits = 3)),
             x = "Time (years)", y = "Survival probability", color = strata_col) +
        theme_prism(base_size = 12) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
              plot.subtitle = element_text(hjust = 0.5, size = 11))
}

plot_forest <- function(coef_df) {
    df <- coef_df
    df <- df[is.finite(df$hazard_ratio) & is.finite(df$hr_lower) &
                 is.finite(df$hr_upper) & !is.na(df$pval), ]
    df$variable <- factor(df$variable, levels = rev(df$variable))
    df$sig <- ifelse(df$pval < 0.001, "***",
                     ifelse(df$pval < 0.01, "**",
                            ifelse(df$pval < 0.05, "*", "")))
    df$label <- sprintf("%.2f (%.2f-%.2f) %s",
                        df$hazard_ratio, df$hr_lower, df$hr_upper, df$sig)
    df$significant <- df$pval < 0.05

    x_min <- min(df$hr_lower, na.rm = TRUE) * 0.7
    x_max <- max(df$hr_upper, na.rm = TRUE) * 1.3

    ggplot(df, aes(x = hazard_ratio, y = variable)) +
        geom_vline(xintercept = 1, linetype = "dashed",
                   color = "grey50", linewidth = 0.5) +
        geom_errorbar(aes(xmin = hr_lower, xmax = hr_upper),
                      width = 0.25, linewidth = 0.7, color = "grey30") +
        geom_point(aes(color = significant, size = significant)) +
        geom_text(aes(label = label), hjust = -0.1, vjust = -0.8, size = 3.2) +
        scale_color_manual(values = c(`FALSE` = "grey50", `TRUE` = "#E74C3C"),
                           guide = "none") +
        scale_size_manual(values = c(`FALSE` = 2.5, `TRUE` = 3.5),
                          guide = "none") +
        scale_x_log10(limits = c(x_min, x_max)) +
        labs(title = "Hazard ratios (Cox PH model)",
             subtitle = "* p<0.05, ** p<0.01, *** p<0.001",
             x = "Hazard ratio (log scale)", y = NULL) +
        theme_prism(base_size = 12) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
              plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
              axis.text.y = element_text(size = 11))
}

plot_risk_groups <- function(result) {
    clinical  <- result$clinical
    time_col  <- result$time_col
    event_col <- result$event_col
    risk_col  <- result$risk_col

    risk_data <- clinical[!is.na(clinical[[risk_col]]), ]
    f <- as.formula(sprintf("Surv(%s, %s) ~ %s",
                            time_col, event_col, risk_col))
    fit <- .fit_surv(f, risk_data)
    lr <- survdiff(f, data = risk_data)
    lr_p <- 1 - pchisq(lr$chisq, length(lr$n) - 1)

    n_groups <- length(unique(risk_data[[risk_col]]))
    palette <- c("#E74C3C", "#2E86C1", "#27AE60", "#F39C12")[seq_len(n_groups)]

    if (.has_survminer) {
        return(ggsurvplot(
            fit, data = risk_data,
            risk.table = TRUE,
            pval = TRUE, pval.method = TRUE,
            conf.int = TRUE,
            palette = palette,
            title = sprintf("Survival by risk group - %s", result$dataset_name),
            subtitle = sprintf("Stratification: %s", result$risk_strata_method),
            xlab = "Time (years)", ylab = "Survival probability",
            legend.title = "Risk group",
            ggtheme = theme_prism(base_size = 12),
            risk.table.y.text = FALSE,
            fontsize = 3.5
        ))
    }

    df <- .extract_surv_data(fit, risk_col)
    ggplot(df, aes(time, surv, color = strata)) +
        geom_step(linewidth = 1) +
        scale_color_manual(values = palette) +
        scale_y_continuous(labels = scales::percent_format(), limits = c(0, 1)) +
        labs(title = sprintf("Survival by risk group - %s", result$dataset_name),
             subtitle = sprintf("Log-rank p = %s", format.pval(lr_p, digits = 3)),
             x = "Time (years)", y = "Survival probability",
             color = "Risk group") +
        theme_prism(base_size = 12) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
              plot.subtitle = element_text(hjust = 0.5, size = 11))
}

plot_diagnostics <- function(ph_test, output_dir = "results") {
    n_vars <- nrow(ph_test$table) - 1L
    png_path <- file.path(output_dir, "schoenfeld_diagnostics.png")
    grDevices::png(png_path, width = 10,
                   height = max(4, 3 * ceiling(n_vars / 2L)),
                   units = "in", res = 300)
    par(mfrow = c(ceiling(n_vars / 2L), min(2L, n_vars)))
    plot(ph_test); grDevices::dev.off()
    cat(sprintf("   Saved: %s\n", png_path))

    svg_path <- file.path(output_dir, "schoenfeld_diagnostics.svg")
    tryCatch({
        grDevices::svg(svg_path, width = 10,
                       height = max(4, 3 * ceiling(n_vars / 2L)))
        par(mfrow = c(ceiling(n_vars / 2L), min(2L, n_vars)))
        plot(ph_test); grDevices::dev.off()
        cat(sprintf("   Saved: %s\n", svg_path))
    }, error = function(e) {
        cat("   (SVG export failed for diagnostics)\n")
    })
    invisible(ph_test)
}

plot_cumulative_hazard <- function(result) {
    clinical  <- result$clinical
    time_col  <- result$time_col
    event_col <- result$event_col
    f <- as.formula(sprintf("Surv(%s, %s) ~ 1", time_col, event_col))
    fit <- .fit_surv(f, clinical)
    df <- data.frame(time = fit$time, cumhaz = fit$cumhaz)
    ggplot(df, aes(time, cumhaz)) +
        geom_step(color = "#2E86C1", linewidth = 1) +
        labs(title = sprintf("Cumulative hazard - %s", result$dataset_name),
             x = "Time (years)", y = "Cumulative hazard") +
        theme_prism(base_size = 12) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
}

.extract_surv_data <- function(fit, strata_name) {
    labels <- names(fit$strata)
    labels <- sub(sprintf("^%s=", strata_name), "", labels)
    data.frame(
        time   = fit$time,
        surv   = fit$surv,
        strata = rep(labels, fit$strata),
        stringsAsFactors = FALSE
    )
}
