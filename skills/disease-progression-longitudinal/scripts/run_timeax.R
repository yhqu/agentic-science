# run_timeax.R
# Invoke TimeAx multiple-trajectory alignment, write pseudotime, seed
# features, summary metrics, and diagnostic plots to an output directory.
#
# Usage:
#   Rscript run_timeax.R --data data.csv --metadata meta.csv \
#                         --patient-column patient_id --time-column timepoint \
#                         --n-iterations 100 --n-seeds 50 \
#                         --random-state 42 --out-dir out/

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

suppressPackageStartupMessages({
    if (!requireNamespace("optparse", quietly = TRUE)) install.packages("optparse")
    library(optparse)
    library(jsonlite)
})

option_list <- list(
    make_option("--data",             type = "character"),
    make_option("--metadata",         type = "character"),
    make_option("--patient-column",   type = "character", default = "patient_id"),
    make_option("--time-column",      type = "character", default = "timepoint"),
    make_option("--n-iterations",     type = "integer",   default = 100L),
    make_option("--n-seeds",          type = "integer",   default = 50L),
    make_option("--random-state",     type = "integer",   default = 42L),
    make_option("--out-dir",          type = "character", default = "out")
)
opt <- parse_args(OptionParser(option_list = option_list))
dir.create(opt$`out-dir`, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("TimeAx", quietly = TRUE)) {
    if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
    remotes::install_github("amitfrish/TimeAx", upgrade = "never")
}
suppressPackageStartupMessages({
    library(TimeAx)
    library(ggplot2)
    if (requireNamespace("ggprism", quietly = TRUE)) library(ggprism)
})

set.seed(opt$`random-state`)
cat("Reading inputs...\n")
data <- read.csv(opt$data, row.names = 1, check.names = FALSE)
metadata <- read.csv(opt$metadata, check.names = FALSE)

patient_col <- opt$`patient-column`
time_col    <- opt$`time-column`
stopifnot(patient_col %in% colnames(metadata),
          time_col    %in% colnames(metadata))

samples <- as.character(metadata$sample_id %||% colnames(data))
samples <- intersect(samples, colnames(data))
metadata <- metadata[match(samples, metadata$sample_id), ]
data <- data[, samples, drop = FALSE]

if (any(data < 0, na.rm = TRUE)) {
    cat("warning: negative values present — TimeAx ratio mode disabled\n")
    ratio_mode <- FALSE
} else {
    ratio_mode <- TRUE
}

cat("Running TimeAx alignment...\n")
model <- TimeAx::modelCreation(
    trainData     = as.matrix(data),
    sampleNames   = samples,
    subject_ids   = as.character(metadata[[patient_col]]),
    numOfIter     = opt$`n-iterations`,
    numOfTopFeatures = opt$`n-seeds`,
    no_cores      = 1L,
    ratio         = ratio_mode
)

pseudotime <- TimeAx::predictByConsensus(model, as.matrix(data))$predictions
pseudotime <- as.numeric(pseudotime)
seed_features <- model$seeds %||% character(0)

cat("Computing within-patient monotonicity...\n")
mono_per_patient <- tapply(seq_along(pseudotime),
                           metadata[[patient_col]],
                           function(idx) {
                               if (length(idx) < 2L) return(NA_real_)
                               suppressWarnings(
                                   cor(pseudotime[idx],
                                       as.numeric(metadata[[time_col]][idx]),
                                       method = "spearman"))
                           })
monotonicity <- mean(abs(mono_per_patient), na.rm = TRUE)

cat("Computing LOO robustness...\n")
robustness <- tryCatch({
    TimeAx::robustness(model, trainData = as.matrix(data),
                       sampleNames = samples,
                       subject_ids = as.character(metadata[[patient_col]]),
                       no_cores = 1L)$robustness
}, error = function(e) NA_real_)

results <- list(
    monotonicity      = monotonicity,
    robustness        = robustness,
    n_seed_features   = length(seed_features),
    n_iterations_used = opt$`n-iterations`,
    ratio_mode        = ratio_mode
)

write.csv(data.frame(sample_id = samples, pseudotime = pseudotime),
          file = file.path(opt$`out-dir`, "pseudotime.csv"),
          row.names = FALSE)
write.csv(data.frame(feature = seed_features),
          file = file.path(opt$`out-dir`, "seed_features.csv"),
          row.names = FALSE)
writeLines(jsonlite::toJSON(results, auto_unbox = TRUE, pretty = TRUE),
           file.path(opt$`out-dir`, "results.json"))

# ---- diagnostic plots ----
.theme <- if (requireNamespace("ggprism", quietly = TRUE)) ggprism::theme_prism() else theme_minimal()

plot_df <- data.frame(
    sample_id    = samples,
    pseudotime   = pseudotime,
    actual_time  = as.numeric(metadata[[time_col]]),
    patient_id   = as.character(metadata[[patient_col]])
)

p1 <- ggplot(plot_df, aes(actual_time, pseudotime, color = patient_id)) +
    geom_line(alpha = 0.7) + geom_point(size = 2) +
    .theme + theme(legend.position = "none") +
    labs(title = "Pseudotime vs. actual time", x = "Actual time", y = "Pseudotime")
ggsave(file.path(opt$`out-dir`, "timeax_pseudotime_vs_time.png"), p1,
       width = 8, height = 6, dpi = 300)
ggsave(file.path(opt$`out-dir`, "timeax_pseudotime_vs_time.svg"), p1,
       width = 8, height = 6)

prog_rates <- vapply(split(plot_df, plot_df$patient_id),
                     function(d) {
                         if (nrow(d) < 2L) return(NA_real_)
                         (max(d$pseudotime) - min(d$pseudotime)) /
                             max(diff(range(d$actual_time)), 1e-9)
                     },
                     numeric(1))
prog_df <- data.frame(patient_id = names(prog_rates),
                      progression_rate = prog_rates)
prog_df <- prog_df[order(prog_df$progression_rate), ]
prog_df$patient_id <- factor(prog_df$patient_id, levels = prog_df$patient_id)
p2 <- ggplot(prog_df, aes(patient_id, progression_rate)) +
    geom_col(fill = "#2E86C1") +
    .theme + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = "Progression rate per patient",
         x = "Patient", y = "Pseudotime change / unit time")
ggsave(file.path(opt$`out-dir`, "timeax_progression_rates.png"), p2,
       width = 9, height = 6, dpi = 300)
ggsave(file.path(opt$`out-dir`, "timeax_progression_rates.svg"), p2,
       width = 9, height = 6)

if (length(seed_features) > 0L) {
    present <- intersect(seed_features, rownames(data))
    if (length(present) > 0L) {
        top_seeds <- head(present, 6L)
        seed_long <- do.call(rbind, lapply(top_seeds, function(g) {
            data.frame(feature = g,
                       pseudotime = pseudotime,
                       expression = as.numeric(data[g, samples]),
                       stringsAsFactors = FALSE)
        }))
        p3 <- ggplot(seed_long, aes(pseudotime, expression)) +
            geom_point(alpha = 0.6) +
            geom_smooth(method = "loess", se = FALSE, color = "#E74C3C") +
            facet_wrap(~feature, scales = "free_y") +
            .theme +
            labs(title = "Seed feature dynamics", x = "Pseudotime", y = "Expression")
        ggsave(file.path(opt$`out-dir`, "timeax_seed_dynamics.png"), p3,
               width = 10, height = 7, dpi = 300)
        ggsave(file.path(opt$`out-dir`, "timeax_seed_dynamics.svg"), p3,
               width = 10, height = 7)
    }
}

uncertainty <- abs(pseudotime - rank(pseudotime) / length(pseudotime))
u_df <- data.frame(uncertainty = uncertainty)
p4 <- ggplot(u_df, aes(uncertainty)) +
    geom_histogram(bins = 30, fill = "#27AE60", alpha = 0.7) +
    .theme + labs(title = "Pseudotime uncertainty",
                   x = "Deviation from rank-1 ordering", y = "Count")
ggsave(file.path(opt$`out-dir`, "timeax_uncertainty.png"), p4,
       width = 7, height = 5, dpi = 300)
ggsave(file.path(opt$`out-dir`, "timeax_uncertainty.svg"), p4,
       width = 7, height = 5)

cat("okay TimeAx finished\n")
cat(sprintf("  monotonicity: %.3f\n", monotonicity))
cat(sprintf("  robustness:   %s\n",
            ifelse(is.na(robustness), "NA", sprintf("%.3f", robustness))))
cat(sprintf("  seed features: %d\n", length(seed_features)))
