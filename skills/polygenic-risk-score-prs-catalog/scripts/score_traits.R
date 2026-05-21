# ============================================================================
# PRS — multi-trait scoring of a reference panel using PGS Catalog weights
# ----------------------------------------------------------------------------
# Expects in the calling environment:
#   ref_data        from load_reference_data()
#   trait_weights   from load_demo_weights() or download_pgs_weights() x N
#
# Creates in the calling environment:
#   all_results     list with per-trait scores, combined wide-form matrix,
#                   inter-trait correlation matrix, match reports, and
#                   downstream metadata
# ============================================================================

cat("=== Multi-trait PRS scoring ===\n\n")

if (!exists("ref_data") || !is.list(ref_data)) {
    stop("'ref_data' not found in the global environment. Run:\n",
         "  source('scripts/load_reference_data.R')\n",
         "  ref_data <- load_reference_data()")
}
if (!exists("trait_weights") ||
    !is.list(trait_weights) || length(trait_weights) == 0L) {
    stop("'trait_weights' not found. Run:\n",
         "  source('scripts/load_pgs_weights.R')\n",
         "  trait_weights <- load_demo_weights()")
}

suppressPackageStartupMessages({
    library(bigsnpr)
    library(bigstatsr)
    library(data.table)
    library(dplyr)
})

# --- inputs ----------------------------------------------------------------

.G          <- ref_data$obj_bigsnp$genotypes
.fam        <- ref_data$obj_bigsnp$fam
.map        <- ref_data$obj_bigsnp$map
.pop_labels <- ref_data$pop_labels
.n_samples  <- nrow(.fam)

cat("  reference: ", .n_samples, " individuals\n", sep = "")
cat("  traits   : ", length(trait_weights), "\n", sep = "")
cat("  ids      : ",
    paste(names(trait_weights), collapse = ", "), "\n\n", sep = "")

# --- helper: match weights to reference map, score, summarise --------------

.match_and_score <- function(weights_data, obj_bigsnp, pop_labels) {
    weights <- weights_data$weights
    map     <- obj_bigsnp$map
    G       <- obj_bigsnp$genotypes
    fam     <- obj_bigsnp$fam

    ref_map <- data.frame(
        chr      = as.integer(map$chromosome),
        pos      = as.integer(map$physical.pos),
        a0       = map$allele2,
        a1       = map$allele1,
        map_idx  = seq_len(nrow(map)),
        stringsAsFactors = FALSE
    )

    wt <- data.frame(
        chr    = weights$chr,
        pos    = weights$pos,
        a1     = toupper(weights$effect_allele),
        a0     = if ("other_allele" %in% names(weights))
                     toupper(weights$other_allele) else NA_character_,
        weight = weights$weight,
        stringsAsFactors = FALSE
    )
    if ("rsid" %in% names(weights)) wt$rsid <- weights$rsid

    merged <- merge(wt, ref_map, by = c("chr", "pos"),
                    suffixes = c("_wt", "_ref"), allow.cartesian = FALSE)

    if (nrow(merged) > 0L) {
        direct  <- toupper(merged$a1_wt) == toupper(merged$a1_ref)
        flipped <- toupper(merged$a1_wt) == toupper(merged$a0_ref)

        merged$weight_aligned <- merged$weight
        merged$weight_aligned[flipped] <- -merged$weight[flipped]

        keep <- direct | flipped
        matched <- merged[keep, , drop = FALSE]
        matched <- matched[!duplicated(matched$map_idx), , drop = FALSE]
    } else {
        matched <- merged
    }

    n_in     <- nrow(weights)
    n_match  <- nrow(matched)
    rate_pct <- round(100 * n_match / n_in, 1)

    prs_raw <- bigsnpr::big_prodVec(G, matched$weight_aligned,
                                    ind.col = matched$map_idx)
    prs_z   <- (prs_raw - mean(prs_raw)) / stats::sd(prs_raw)

    scores <- data.frame(
        FID            = fam$family.ID,
        IID            = fam$sample.ID,
        prs_raw        = prs_raw,
        prs_zscore     = prs_z,
        prs_percentile = rank(prs_z) / length(prs_z) * 100,
        stringsAsFactors = FALSE
    )
    if (!is.null(pop_labels)) {
        scores <- merge(scores, pop_labels, by = "IID", all.x = TRUE)
    }

    match_report <- data.frame(
        step = c("Input weights", "Matched to genotypes", "Unmatched"),
        n    = c(n_in, n_match, n_in - n_match),
        pct  = c(100, rate_pct, round(100 - rate_pct, 1))
    )

    snp_weights_out <- data.frame(
        chr             = matched$chr,
        pos             = matched$pos,
        a1              = matched$a1_wt,
        a0              = matched$a0_ref,
        weight_original = matched$weight,
        weight_aligned  = matched$weight_aligned
    )
    if ("rsid" %in% names(matched)) snp_weights_out$rsid <- matched$rsid

    list(scores       = scores,
         match_report = match_report,
         snp_weights  = snp_weights_out)
}

# --- score every trait -----------------------------------------------------

per_trait       <- list()
match_reports   <- list()
snp_weights_all <- list()

for (trait_name in names(trait_weights)) {
    tw <- trait_weights[[trait_name]]
    cat("[", trait_name, "] scoring ", tw$trait_name,
        " (", tw$pgs_id, ")\n", sep = "")

    res <- .match_and_score(tw, ref_data$obj_bigsnp, .pop_labels)
    mr  <- res$match_report
    cat("  matched: ", format(mr$n[2], big.mark = ","), " / ",
        format(mr$n[1], big.mark = ","), " weights (",
        mr$pct[2], "%)\n", sep = "")
    cat("  PRS z range: ", round(min(res$scores$prs_zscore), 2),
        " to ", round(max(res$scores$prs_zscore), 2), "\n", sep = "")

    per_trait[[trait_name]]       <- res$scores
    match_reports[[trait_name]]   <- res$match_report
    snp_weights_all[[trait_name]] <- res$snp_weights

    if ("super_population" %in% names(res$scores)) {
        pop_sum <- res$scores %>%
            dplyr::group_by(super_population) %>%
            dplyr::summarise(n = dplyr::n(),
                             mean_z = round(mean(prs_zscore), 3),
                             .groups = "drop") %>%
            dplyr::arrange(dplyr::desc(mean_z))
        cat("  super-population means:\n")
        for (r in seq_len(nrow(pop_sum))) {
            cat("    ", pop_sum$super_population[r], ": z = ",
                sprintf("%+.3f", pop_sum$mean_z[r]),
                " (n = ", pop_sum$n[r], ")\n", sep = "")
        }
    }
    cat("\n")
}

# --- combined wide-format and composite risk -------------------------------

cat("=== Combined scores ===\n\n")
base_df <- per_trait[[1]][, c("IID", "FID")]
if ("population"       %in% names(per_trait[[1]]))
    base_df$population       <- per_trait[[1]]$population
if ("super_population" %in% names(per_trait[[1]]))
    base_df$super_population <- per_trait[[1]]$super_population

for (trait_name in names(per_trait)) {
    col <- paste0("prs_", trait_name)
    base_df[[col]] <- per_trait[[trait_name]]$prs_zscore[
        match(base_df$IID, per_trait[[trait_name]]$IID)]
}

prs_cols <- grep("^prs_", names(base_df), value = TRUE)
base_df$composite_risk       <- rowMeans(
    base_df[, prs_cols, drop = FALSE], na.rm = TRUE)
base_df$composite_percentile <- rank(base_df$composite_risk) /
    nrow(base_df) * 100

combined_scores <- base_df

prs_matrix <- as.matrix(combined_scores[, prs_cols])
colnames(prs_matrix) <- sub("^prs_", "", colnames(prs_matrix))
cor_matrix <- cor(prs_matrix, use = "pairwise.complete.obs")

cat("  combined: ", nrow(combined_scores), " individuals x ",
    length(prs_cols), " traits\n", sep = "")
cat("  composite risk z range: ",
    round(min(combined_scores$composite_risk), 2), " to ",
    round(max(combined_scores$composite_risk), 2), "\n\n", sep = "")

cat("  inter-trait PRS correlation:\n")
print(round(cor_matrix, 3))

# --- package as all_results -----------------------------------------------

all_results <- list(
    per_trait       = per_trait,
    combined_scores = combined_scores,
    cor_matrix      = cor_matrix,
    match_reports   = match_reports,
    snp_weights     = snp_weights_all,
    trait_weights   = trait_weights,
    n_traits        = length(per_trait),
    n_individuals   = nrow(combined_scores),
    trait_names     = names(per_trait)
)

cat("\n✓ Multi-trait PRS scoring completed successfully! (",
    length(per_trait), " traits, ", nrow(combined_scores),
    " individuals)\n", sep = "")
