# ============================================================================
# PRS — export multi-trait results to CSV + RDS + plain-text report
# ----------------------------------------------------------------------------
# Public function:
#   export_all(all_results, output_dir = "results")
# ============================================================================

suppressPackageStartupMessages({
    library(data.table)
    library(dplyr)
})

# --- internal: per-population, per-trait summary tibble --------------------

.population_summary <- function(combined_scores) {
    if (!"super_population" %in% names(combined_scores)) return(NULL)

    prs_cols     <- grep("^prs_", names(combined_scores), value = TRUE)
    trait_labels <- sub("^prs_", "", prs_cols)

    rows <- lapply(seq_along(prs_cols), function(i) {
        col <- prs_cols[i]
        combined_scores %>%
            dplyr::filter(!is.na(super_population)) %>%
            dplyr::group_by(super_population) %>%
            dplyr::summarise(
                n      = dplyr::n(),
                mean_z = round(mean(.data[[col]], na.rm = TRUE), 4),
                sd_z   = round(sd(  .data[[col]], na.rm = TRUE), 4),
                min_z  = round(min( .data[[col]], na.rm = TRUE), 4),
                max_z  = round(max( .data[[col]], na.rm = TRUE), 4),
                .groups = "drop"
            ) %>%
            dplyr::mutate(trait = trait_labels[i])
    })

    composite <- combined_scores %>%
        dplyr::filter(!is.na(super_population)) %>%
        dplyr::group_by(super_population) %>%
        dplyr::summarise(
            n      = dplyr::n(),
            mean_z = round(mean(composite_risk, na.rm = TRUE), 4),
            sd_z   = round(sd(  composite_risk, na.rm = TRUE), 4),
            min_z  = round(min( composite_risk, na.rm = TRUE), 4),
            max_z  = round(max( composite_risk, na.rm = TRUE), 4),
            .groups = "drop"
        ) %>%
        dplyr::mutate(trait = "COMPOSITE")

    do.call(rbind, c(rows, list(composite)))
}

# --- internal: trait-info block for the RDS payload -----------------------

.trait_info_list <- function(trait_weights) {
    lapply(trait_weights, function(tw) {
        list(
            pgs_id        = tw$pgs_id,
            trait_name    = tw$trait_name,
            short_name    = tw$short_name,
            score_name    = tw$score_meta$name,
            variants_total = tw$score_meta$variants_number,
            publication   = paste0(
                tw$score_meta$publication$firstauthor,
                " (",
                substr(tw$score_meta$publication$date_publication, 1, 4),
                ")")
        )
    })
}

# --- internal: emit a plain-text summary ----------------------------------

.write_text_report <- function(all_results, output_dir) {
    path <- file.path(output_dir, "analysis_report.txt")
    lines <- c(
        "=== Multi-trait polygenic risk score analysis ===",
        paste("Date          :", Sys.time()),
        paste("Method        : PGS Catalog (pre-computed weights)"),
        paste("Reference     : 1000 Genomes Phase 3 (",
              all_results$n_individuals, " individuals)", sep = ""),
        ""
    )

    lines <- c(lines, "--- Trait summary ---")
    for (t in all_results$trait_names) {
        tw <- all_results$trait_weights[[t]]
        mr <- all_results$match_reports[[t]]
        lines <- c(lines,
            paste0(t, ": ", tw$trait_name, " (", tw$pgs_id, ")"),
            paste0("  matched: ", format(mr$n[2], big.mark = ","), " / ",
                   format(mr$n[1], big.mark = ","),
                   " (", mr$pct[2], "%)")
        )
    }

    lines <- c(lines, "",
        "--- Inter-trait correlation matrix ---",
        paste(utils::capture.output(
            print(round(all_results$cor_matrix, 3))), collapse = "\n"),
        "",
        "--- Output files ---",
        "combined_prs_scores.csv             wide-format (individual x trait)",
        "prs_scores_<trait>.csv              per-trait individual scores",
        "prs_correlation_matrix.csv          trait-trait PRS correlation",
        "population_summary.csv              mean PRS by super-population",
        "match_reports.csv                   per-trait variant matching",
        "prs_analysis.rds                    complete analysis object",
        "distribution_<trait>.png/svg        per-trait PRS histograms",
        "population_<trait>.png/svg          per-trait boxplots by population",
        "dashboard_correlation_matrix.png    trait correlation heatmap",
        "dashboard_composite_risk.png        composite risk by population",
        "dashboard_population_heatmap.png    mean PRS x population x trait"
    )
    writeLines(lines, path)
    cat("    -> ", path, "\n", sep = "")
}

# --- public: master export -------------------------------------------------

#' Persist every artefact from score_traits.R / generate_plots.R.
#'
#' @param all_results Output of score_traits.R.
#' @param output_dir  Output directory (default "results").
export_all <- function(all_results, output_dir = "results") {
    cat("\n=== Exporting multi-trait PRS results ===\n\n")
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

    # 1. combined wide-format
    cat("[1/7] combined PRS scores (wide format)\n")
    path <- file.path(output_dir, "combined_prs_scores.csv")
    data.table::fwrite(all_results$combined_scores, path)
    cat("    -> ", path, "\n", sep = "")
    cat("    (", nrow(all_results$combined_scores), " individuals x ",
        all_results$n_traits, " traits)\n", sep = "")
    cat("\n")

    # 2. per-trait scores
    cat("[2/7] per-trait PRS scores\n")
    for (trait_name in all_results$trait_names) {
        fname <- paste0("prs_scores_", tolower(trait_name), ".csv")
        path  <- file.path(output_dir, fname)
        data.table::fwrite(all_results$per_trait[[trait_name]], path)
        cat("    -> ", path, "\n", sep = "")
    }
    cat("\n")

    # 3. correlation matrix
    cat("[3/7] correlation matrix\n")
    cor_df       <- as.data.frame(all_results$cor_matrix)
    cor_df$trait <- rownames(cor_df)
    cor_df       <- cor_df[, c("trait", setdiff(names(cor_df), "trait"))]
    path <- file.path(output_dir, "prs_correlation_matrix.csv")
    data.table::fwrite(cor_df, path)
    cat("    -> ", path, "\n\n", sep = "")

    # 4. population summary
    cat("[4/7] super-population summary\n")
    pop_summary <- .population_summary(all_results$combined_scores)
    if (!is.null(pop_summary)) {
        path <- file.path(output_dir, "population_summary.csv")
        data.table::fwrite(pop_summary, path)
        cat("    -> ", path, "\n\n", sep = "")
    } else {
        cat("    skipped (no population labels)\n\n")
    }

    # 5. match reports
    cat("[5/7] match reports\n")
    rows <- lapply(names(all_results$match_reports), function(t) {
        mr       <- all_results$match_reports[[t]]
        mr$trait <- t
        mr
    })
    match_combined <- do.call(rbind, rows)
    path <- file.path(output_dir, "match_reports.csv")
    data.table::fwrite(match_combined, path)
    cat("    -> ", path, "\n\n", sep = "")

    # 6. RDS analysis object
    cat("[6/7] analysis object (RDS)\n")
    obj <- list(
        pathway         = "pgs_catalog_multi",
        combined_scores = all_results$combined_scores,
        per_trait       = all_results$per_trait,
        cor_matrix      = all_results$cor_matrix,
        match_reports   = all_results$match_reports,
        snp_weights     = all_results$snp_weights,
        trait_info      = .trait_info_list(all_results$trait_weights),
        parameters      = list(
            method          = "PGS Catalog (pre-computed weights)",
            n_traits        = all_results$n_traits,
            trait_names     = all_results$trait_names,
            n_individuals   = all_results$n_individuals,
            reference_panel = "1000 Genomes Phase 3",
            genome_build    = "GRCh37"
        )
    )
    path <- file.path(output_dir, "prs_analysis.rds")
    saveRDS(obj, path)
    cat("    -> ", path, "\n", sep = "")
    cat("    load with: obj <- readRDS('", path, "')\n\n", sep = "")

    # 7. text report
    cat("[7/7] plain-text report\n")
    .write_text_report(all_results, output_dir)

    cat("\n=== Export Complete ===\n")
    cat("Files written to: ", output_dir, "/\n", sep = "")
}
