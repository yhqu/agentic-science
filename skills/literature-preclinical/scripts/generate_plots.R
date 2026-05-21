# generate_plots.R
# R-side rendering of the preclinical frequency plots using ggplot2 + ggprism.
# Provides an alternative to generate_plots.py for R-only environments.
#
# Inputs (function args):
#   - input_dir: directory containing experiment_extraction.csv
#   - output_dir: where PNG + SVG plots are written
# Outputs:
#   - <output_dir>/experiment_frequency_plots.png
#   - <output_dir>/experiment_frequency_plots.svg (best effort)
#
# Example:
#   source("scripts/generate_plots.R")
#   generate_all_plots(input_dir = "preclinical_results",
#                     output_dir = "preclinical_results")

.req <- function(pkg, cran = TRUE) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Install %s with %s.",
                 pkg, if (cran) "install.packages" else "BiocManager::install"),
         call. = FALSE)
  }
}

#' Save a ggplot in PNG (always) and SVG (best effort)
.save_plot <- function(plot, base_path, width = 12, height = 8, dpi = 300) {
  png_path <- sub("\\.(svg|png)$", ".png", base_path)
  if (!grepl("\\.png$", png_path)) png_path <- paste0(png_path, ".png")
  ggplot2::ggsave(png_path, plot = plot, width = width, height = height,
                  dpi = dpi, device = "png")
  message(sprintf("   saved: %s", png_path))

  svg_path <- sub("\\.(svg|png)$", ".svg", base_path)
  if (!grepl("\\.svg$", svg_path)) svg_path <- paste0(svg_path, ".svg")
  ok <- tryCatch({
    ggplot2::ggsave(svg_path, plot = plot, width = width, height = height,
                    device = "svg")
    TRUE
  }, error = function(e) FALSE)
  if (!ok) {
    ok2 <- tryCatch({
      grDevices::svg(svg_path, width = width, height = height)
      print(plot)
      grDevices::dev.off()
      TRUE
    }, error = function(e) FALSE)
    if (!ok2) message("   (SVG export failed; PNG written)")
    else      message(sprintf("   saved: %s (via base svg)", svg_path))
  } else {
    message(sprintf("   saved: %s", svg_path))
  }
}

#' Top-N counts from a semicolon-separated string column
.top_counts <- function(col_values, top_n = 10) {
  parts <- unlist(strsplit(as.character(col_values), ";", fixed = TRUE))
  parts <- trimws(parts)
  parts <- parts[nzchar(parts)]
  if (length(parts) == 0) return(data.frame(term = character(),
                                            count = integer()))
  tab <- sort(table(parts), decreasing = TRUE)
  if (length(tab) > top_n) tab <- tab[seq_len(top_n)]
  data.frame(term = names(tab), count = as.integer(tab),
             stringsAsFactors = FALSE)
}

#' Generate the four-panel frequency figure
#'
#' @param input_dir Directory containing experiment_extraction.csv
#' @param output_dir Where to write PNG and SVG
#' @param top_n Number of categories per panel (default 10)
generate_all_plots <- function(input_dir = "preclinical_results",
                               output_dir = "preclinical_results",
                               top_n = 10) {
  .req("ggplot2"); .req("ggprism")
  if (requireNamespace("patchwork", quietly = TRUE)) {
    library(patchwork)
  } else {
    stop("Install patchwork with: install.packages('patchwork')", call. = FALSE)
  }

  csv_path <- file.path(input_dir, "experiment_extraction.csv")
  if (!file.exists(csv_path))
    stop(sprintf("Not found: %s", csv_path), call. = FALSE)

  df <- utils::read.csv(csv_path, stringsAsFactors = FALSE)
  for (col in c("cell_lines", "animal_models",
                "assay_categories", "endpoint_categories")) {
    if (!col %in% colnames(df)) df[[col]] <- ""
  }

  cl_df  <- .top_counts(df$cell_lines, top_n)
  am_df  <- .top_counts(df$animal_models, top_n)
  ay_df  <- .top_counts(df$assay_categories, top_n)
  ep_df  <- .top_counts(df$endpoint_categories, top_n)

  make_panel <- function(d, title, color) {
    if (nrow(d) == 0) {
      return(ggplot2::ggplot() +
               ggplot2::annotate("text", x = 0, y = 0, label = "no data") +
               ggprism::theme_prism() +
               ggplot2::ggtitle(title))
    }
    d$term <- factor(d$term, levels = rev(d$term))
    ggplot2::ggplot(d, ggplot2::aes(x = count, y = term)) +
      ggplot2::geom_col(fill = color) +
      ggprism::theme_prism() +
      ggplot2::labs(title = title, x = "Papers", y = NULL) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
  }

  p1 <- make_panel(cl_df, "Cell lines",       "#1B9E77")
  p2 <- make_panel(am_df, "Animal models",    "#D95F02")
  p3 <- make_panel(ay_df, "Assay categories", "#7570B3")
  p4 <- make_panel(ep_df, "In vivo endpoints","#E7298A")
  panel <- (p1 | p2) / (p3 | p4) +
    patchwork::plot_annotation(
      title = "Preclinical extraction — top categories",
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold",
                                                                size = 14,
                                                                hjust = 0.5))
    )

  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  base <- file.path(output_dir, "experiment_frequency_plots")
  .save_plot(panel, base, width = 12, height = 8, dpi = 300)
  cat(sprintf("✓ All plots generated successfully: %s.png\n", base))
  invisible(panel)
}
