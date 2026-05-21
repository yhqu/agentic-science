#' Pick a soft-thresholding power for scale-free topology.
#'
#' Tests powers 1..20 via `pickSoftThreshold`, plots scale-free R² and mean
#' connectivity, and returns the recommended power. The plot is saved as PNG
#' (always) and SVG (best-effort).

library(WGCNA)
source(file.path(dirname(sys.frame(1)$ofile %||% "."), "plotting_helpers.R"))

pick_soft_power <- function(datExpr, powers = 1:20,
                            output_file = "soft_power_selection") {
  sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 5,
                           networkType = "signed")

  draw_plot <- function() {
    par(mfrow = c(1, 2))
    sfit <- -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2]
    plot(sft$fitIndices[, 1], sfit, type = "n",
         xlab = "Soft threshold (power)",
         ylab = expression(paste("signed R"^2, " (scale-free fit)")),
         main = "Scale Independence")
    text(sft$fitIndices[, 1], sfit, labels = powers, col = "red")
    abline(h = 0.85, col = "steelblue", lty = 2)

    plot(sft$fitIndices[, 1], sft$fitIndices[, 5], type = "n",
         xlab = "Soft threshold (power)",
         ylab = "Mean connectivity",
         main = "Mean Connectivity")
    text(sft$fitIndices[, 1], sft$fitIndices[, 5],
         labels = powers, col = "red")
  }

  save_plot(draw_plot, sub("\\.(png|svg)$", "", output_file),
            width = 10, height = 5, res = 300)

  # Recommended power: smallest with R² > 0.85; fall back to max-R²
  rec <- sft$powerEstimate
  if (is.na(rec) || is.null(rec)) {
    sfit <- -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2]
    rec  <- powers[which.max(sfit)]
    message(sprintf(
      "No power reached R² ≥ 0.85; falling back to power=%d (R²=%.2f)",
      rec, max(sfit, na.rm = TRUE)
    ))
  } else {
    message(sprintf("✓ Recommended power = %d (R² = %.2f)",
                    rec, sft$fitIndices$SFT.R.sq[rec]))
  }

  list(sft = sft, power = rec)
}
