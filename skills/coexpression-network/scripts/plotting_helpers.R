#' Helpers for saving WGCNA plots as PNG (always) and SVG (best-effort).
#'
#' `save_plot()` writes a PNG and then attempts SVG. If SVG fails (e.g.
#' `svglite` not installed, headless system without Cairo), the PNG is the
#' permanent record. No exception bubbles up.
#'
#' `%||%` is the standard null-coalescing operator (not present in base R
#' until very recently).

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a


save_plot <- function(draw, base_path, width = 8, height = 6, res = 300) {
  out_dir <- dirname(base_path)
  if (!dir.exists(out_dir) && nzchar(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  png_path <- paste0(base_path, ".png")
  png(png_path, width = width, height = height, units = "in", res = res)
  draw()
  dev.off()
  message(sprintf("  → %s", png_path))

  svg_path <- paste0(base_path, ".svg")
  ok <- tryCatch({
    if (requireNamespace("svglite", quietly = TRUE)) {
      svglite::svglite(svg_path, width = width, height = height)
    } else {
      svg(svg_path, width = width, height = height)
    }
    draw()
    dev.off()
    TRUE
  }, error = function(e) {
    while (length(dev.list()) > 0) dev.off()
    FALSE
  })
  if (ok) {
    message(sprintf("  → %s", svg_path))
  } else {
    message("  (SVG export unavailable; PNG saved)")
  }
}


save_complex_heatmap <- function(ht_builder, base_path, width = 10, height = 8) {
  out_dir <- dirname(base_path)
  if (!dir.exists(out_dir) && nzchar(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  png_path <- paste0(base_path, ".png")
  png(png_path, width = width, height = height, units = "in", res = 300)
  print(ht_builder())
  dev.off()
  message(sprintf("  → %s", png_path))

  svg_path <- paste0(base_path, ".svg")
  ok <- tryCatch({
    if (requireNamespace("svglite", quietly = TRUE)) {
      svglite::svglite(svg_path, width = width, height = height)
    } else {
      svg(svg_path, width = width, height = height)
    }
    print(ht_builder())
    dev.off()
    TRUE
  }, error = function(e) {
    while (length(dev.list()) > 0) dev.off()
    FALSE
  })
  if (ok) message(sprintf("  → %s", svg_path)) else message("  (SVG export unavailable; PNG saved)")
}
