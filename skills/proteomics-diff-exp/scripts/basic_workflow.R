# basic_workflow.R
# limma + DEqMS differential expression pipeline for mass spectrometry proteomics.
#
# Sources after load_example_data.R (or after the user has built `psm_data`,
# `metadata`, and optionally `psm_counts` in the calling environment).
#
# Inputs expected in the global env:
#   psm_data      — PSM-level data.frame with a `gene` column (preferred), OR
#   protein_matrix — protein × sample numeric matrix (alternative)
#   metadata      — data.frame with `condition` factor; row.names = sample IDs
#
# Optional overrides (set before sourcing):
#   comparison_name       (default "miR372-ctrl")
#   padj_threshold        (default 0.05)
#   lfc_threshold         (default 0.58)
#   imputation_method     ("MinProb" | "kNN", default "MinProb")
#   normalization_method  ("median" | "quantile" | "none", default "median")
#
# Outputs created in the calling environment:
#   protein_matrix, raw_matrix, fit_deqms, deqms_results, psm_counts, comparison_name

cat("\n=== Proteomics DE Analysis (limma + DEqMS) ===\n\n")

suppressPackageStartupMessages({
    library(limma)
    library(DEqMS)
    library(matrixStats)
})

# ---- Defaults ----
if (!exists("comparison_name"))      comparison_name      <- "miR372-ctrl"
if (!exists("padj_threshold"))       padj_threshold       <- 0.05
if (!exists("lfc_threshold"))        lfc_threshold        <- 0.58   # log2(1.5)
if (!exists("imputation_method"))    imputation_method    <- "MinProb"
if (!exists("normalization_method")) normalization_method <- "median"

# ---- Pre-flight ----
if (!exists("psm_data") && !exists("protein_matrix")) {
    stop("Provide `psm_data` or `protein_matrix` before sourcing basic_workflow.R")
}
if (!exists("metadata")) {
    stop("Provide `metadata` with a `condition` factor")
}

# ---- Step 1: PSM -> protein aggregation ----
if (exists("psm_data") && !exists("protein_matrix")) {
    cat("1. Aggregating PSMs to protein level (medianSweeping)...\n")

    if (!"gene" %in% colnames(psm_data)) {
        stop("psm_data must contain a `gene` column for protein grouping")
    }
    gene_col <- which(colnames(psm_data) == "gene")
    sample_cols <- which(colnames(psm_data) %in% rownames(metadata))
    if (length(sample_cols) == 0L) sample_cols <- 3:ncol(psm_data)

    psm_log <- psm_data
    psm_log[, sample_cols] <- log2(psm_data[, sample_cols])
    for (j in sample_cols) {
        psm_log[is.infinite(psm_log[, j]), j] <- NA
    }

    protein_matrix <- as.matrix(DEqMS::medianSweeping(psm_log, group_col = gene_col))

    psm_tbl     <- as.data.frame(table(psm_data$gene), stringsAsFactors = FALSE)
    rownames(psm_tbl) <- psm_tbl$Var1
    psm_counts  <- setNames(psm_tbl$Freq, psm_tbl$Var1)

    cat(sprintf("   %d PSMs -> %d proteins\n", nrow(psm_data), nrow(protein_matrix)))
    cat(sprintf("   PSM count range: %d - %d\n\n",
                min(psm_counts), max(psm_counts)))

} else if (exists("protein_matrix") && !exists("psm_counts")) {
    cat("1. Using pre-aggregated protein matrix\n")
    cat("   WARNING: no `psm_counts` provided — DEqMS will degrade to plain limma.\n\n")
    psm_counts <- setNames(rep(1L, nrow(protein_matrix)), rownames(protein_matrix))
}

# ---- Step 2: missingness filter ----
cat("2. Assessing missing values...\n")
raw_matrix <- protein_matrix
n_total    <- nrow(protein_matrix)
pct_missing <- 100 * sum(is.na(protein_matrix)) / prod(dim(protein_matrix))
cat(sprintf("   Total proteins: %d\n", n_total))
cat(sprintf("   Missing values: %.1f%%\n", pct_missing))

keep <- rep(FALSE, nrow(protein_matrix))
for (lvl in levels(metadata$condition)) {
    cond_samples <- rownames(metadata)[metadata$condition == lvl]
    cond_cols    <- which(colnames(protein_matrix) %in% cond_samples)
    if (length(cond_cols) == 0L) next
    nonmiss <- rowSums(!is.na(protein_matrix[, cond_cols, drop = FALSE])) /
        length(cond_cols)
    keep <- keep | (nonmiss >= 0.5)
}
protein_matrix <- protein_matrix[keep, , drop = FALSE]
raw_matrix     <- raw_matrix[keep, , drop = FALSE]
psm_counts     <- psm_counts[rownames(protein_matrix)]
cat(sprintf("   Retained %d proteins (dropped %d with >50%% missingness everywhere)\n\n",
            nrow(protein_matrix), n_total - nrow(protein_matrix)))

# ---- Step 3: imputation ----
cat(sprintf("3. Imputing missing values (%s)...\n", imputation_method))
n_na <- sum(is.na(protein_matrix))

.impute_minprob <- function(mat) {
    for (j in seq_len(ncol(mat))) {
        na_idx <- is.na(mat[, j])
        if (!any(na_idx)) next
        col_vals <- mat[!na_idx, j]
        mat[na_idx, j] <- rnorm(
            n    = sum(na_idx),
            mean = quantile(col_vals, probs = 0.01, na.rm = TRUE),
            sd   = 0.3 * sd(col_vals, na.rm = TRUE)
        )
    }
    mat
}

if (n_na > 0L) {
    if (imputation_method == "MinProb") {
        protein_matrix <- .impute_minprob(protein_matrix)
        cat(sprintf("   Imputed %d values using MinProb\n\n", n_na))
    } else if (imputation_method == "kNN") {
        if (requireNamespace("impute", quietly = TRUE)) {
            protein_matrix <- impute::impute.knn(protein_matrix, k = 10)$data
            cat(sprintf("   Imputed %d values using kNN (k = 10)\n\n", n_na))
        } else {
            cat("   `impute` not installed — falling back to MinProb\n")
            protein_matrix <- .impute_minprob(protein_matrix)
            cat(sprintf("   Imputed %d values using MinProb\n\n", n_na))
        }
    } else {
        stop(sprintf("Unknown imputation_method: %s", imputation_method))
    }
} else {
    cat("   No missing values to impute\n\n")
}

# ---- Step 4: normalization ----
cat(sprintf("4. Normalizing (%s)...\n", normalization_method))
if (normalization_method == "median") {
    col_medians <- matrixStats::colMedians(protein_matrix, na.rm = TRUE)
    protein_matrix <- sweep(protein_matrix, 2, col_medians, "-")
    cat("   Applied median centering\n\n")
} else if (normalization_method == "quantile") {
    protein_matrix <- limma::normalizeBetweenArrays(protein_matrix, method = "quantile")
    cat("   Applied quantile normalization\n\n")
} else if (normalization_method == "none") {
    cat("   No normalization applied\n\n")
} else {
    stop(sprintf("Unknown normalization_method: %s", normalization_method))
}

# ---- Step 5: limma model ----
cat("5. Fitting limma linear model...\n")
gene_matrix <- as.matrix(protein_matrix)
design <- model.matrix(~0 + condition, data = metadata)
colnames(design) <- gsub("^condition", "", colnames(design))

fit1 <- limma::lmFit(gene_matrix, design)
contrast_matrix <- limma::makeContrasts(contrasts = comparison_name, levels = design)
fit2 <- limma::contrasts.fit(fit1, contrasts = contrast_matrix)
fit2 <- limma::eBayes(fit2)
cat(sprintf("   Design columns: %s\n", paste(colnames(design), collapse = ", ")))
cat(sprintf("   Contrast:       %s\n\n", comparison_name))

# ---- Step 6: DEqMS PSM-count moderation ----
cat("6. Applying DEqMS spectraCounteBayes variance correction...\n")
fit2$count <- psm_counts[rownames(fit2$coefficients)]
fit2$count[is.na(fit2$count)] <- 1L
fit_deqms <- DEqMS::spectraCounteBayes(fit2)
cat(sprintf("   PSM count range used: %d - %d\n\n",
            min(fit_deqms$count, na.rm = TRUE),
            max(fit_deqms$count, na.rm = TRUE)))

# ---- Step 7: results table ----
cat("7. Extracting results...\n")
deqms_results <- DEqMS::outputResult(fit_deqms, coef_col = 1)
deqms_results$protein <- rownames(deqms_results)
deqms_results <- deqms_results[order(deqms_results$sca.adj.pval), ]

n_sig_deqms <- sum(deqms_results$sca.adj.pval < padj_threshold &
                       abs(deqms_results$logFC) > lfc_threshold, na.rm = TRUE)
n_sig_limma <- sum(deqms_results$adj.P.Val < padj_threshold &
                       abs(deqms_results$logFC) > lfc_threshold, na.rm = TRUE)
n_up   <- sum(deqms_results$sca.adj.pval < padj_threshold &
                  deqms_results$logFC > lfc_threshold, na.rm = TRUE)
n_down <- sum(deqms_results$sca.adj.pval < padj_threshold &
                  deqms_results$logFC < -lfc_threshold, na.rm = TRUE)

cat("\nokay Proteomics DE analysis completed successfully!\n")
cat(sprintf("  Proteins tested:       %d\n", nrow(deqms_results)))
cat(sprintf("  Comparison:            %s\n", comparison_name))
cat(sprintf("  Thresholds:            sca.adj.pval < %g, |logFC| > %g\n",
            padj_threshold, lfc_threshold))
cat(sprintf("  Significant (DEqMS):   %d (%d up, %d down)\n",
            n_sig_deqms, n_up, n_down))
cat(sprintf("  Significant (limma):   %d\n", n_sig_limma))
cat(sprintf("  Top hit:               %s (logFC = %.2f, sca.adj.pval = %.2e)\n\n",
            deqms_results$protein[1], deqms_results$logFC[1],
            deqms_results$sca.adj.pval[1]))
