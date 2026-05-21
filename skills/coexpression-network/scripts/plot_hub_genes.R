#' Bar plot of the top hub genes per module by hub_score.
#'
#' One vertical bar per gene; bars are coloured by their module. Modules with
#' no hubs (e.g. grey) are skipped.

library(ggplot2)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

source_helpers_once <- function() {
  if (!exists("save_plot", inherits = TRUE)) {
    src <- file.path(dirname(sys.frame(1)$ofile %||% "."), "plotting_helpers.R")
    if (file.exists(src)) source(src, local = parent.frame())
  }
}


plot_hub_genes <- function(hub_list,
                           n_per_module = 5,
                           output_file = "hub_genes_barplot") {
  source_helpers_once()

  rows <- do.call(rbind, lapply(names(hub_list), function(mod) {
    df <- head(hub_list[[mod]], n_per_module)
    if (is.null(df) || nrow(df) == 0) return(NULL)
    df$module <- mod
    df[, c("gene", "module", "hub_score")]
  }))
  if (is.null(rows) || nrow(rows) == 0) {
    message("No hub genes to plot")
    return(invisible(NULL))
  }
  rows$module <- factor(rows$module, levels = unique(rows$module))
  rows$gene   <- factor(rows$gene, levels = rev(unique(rows$gene)))

  module_colors <- setNames(as.character(unique(rows$module)),
                            as.character(unique(rows$module)))

  draw <- function() {
    p <- ggplot(rows, aes(x = hub_score, y = gene, fill = module)) +
      geom_col() +
      scale_fill_manual(values = module_colors) +
      labs(x = "Hub score (|MM| × kWithin)", y = NULL,
           title = sprintf("Top %d hub genes per module", n_per_module)) +
      theme_minimal(base_size = 11) +
      theme(legend.position = "none",
            strip.text = element_text(face = "bold"),
            plot.title.position = "plot") +
      facet_wrap(~ module, scales = "free_y", ncol = 2)
    print(p)
  }
  n_mods <- length(unique(rows$module))
  save_plot(draw, sub("\\.(png|svg)$", "", output_file),
            width = 10, height = max(4, 1.2 * n_mods), res = 300)
}
