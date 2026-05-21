# ============================================================================
# Two-sample MR — instrument extraction, outcome lookup, harmonization
# ----------------------------------------------------------------------------
# Public functions:
#   load_example_data()    — LDL cholesterol -> coronary heart disease demo
#   load_from_opengwas(exposure_id, outcome_id, ...) — by OpenGWAS IDs
#   load_from_files(exp_file, out_file, ...)         — user CSV/TSV files
#
# All three return a harmonised data frame ready for run_mr().
# ============================================================================

# --- package bootstrap -------------------------------------------------------

.ensure_packages <- function() {
    options(repos = c(CRAN = "https://cloud.r-project.org"))
    if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
    if (!requireNamespace("ieugwasr", quietly = TRUE)) install.packages("ieugwasr")
    if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr")
    if (!requireNamespace("TwoSampleMR", quietly = TRUE)) {
        message("Installing TwoSampleMR from GitHub (~2 minutes)...")
        remotes::install_github("MRCIEU/TwoSampleMR", upgrade = "never")
    }
    suppressPackageStartupMessages({
        library(TwoSampleMR)
        library(ieugwasr)
        library(dplyr)
    })
    invisible(TRUE)
}

# --- shared helpers ----------------------------------------------------------

.print_header <- function(title) {
    bar <- paste(rep("=", max(40, nchar(title) + 8)), collapse = "")
    cat("\n", bar, "\n  ", title, "\n", bar, "\n", sep = "")
}

.detect_sep <- function(path) {
    line2 <- readLines(path, n = 2)[2]
    if (grepl("\t", line2)) "\t" else ","
}

.assert_min_snps <- function(dat, minimum = 3L) {
    if (nrow(dat) < minimum) {
        stop(sprintf(
            "Only %d SNPs retained — at least %d are required (MR-Egger needs >= 3). %s",
            nrow(dat), minimum,
            "Consider relaxing the p-value threshold or reviewing harmonisation."))
    }
}

# --- OpenGWAS entry point ----------------------------------------------------

#' Two-sample MR from a pair of OpenGWAS trait IDs.
#'
#' Pulls genome-wide significant instruments for the exposure, looks them up in
#' the outcome GWAS, and harmonises the two effect-allele coding schemes.
#'
#' @param exposure_id  OpenGWAS ID (e.g. "ieu-a-300" — LDL cholesterol).
#' @param outcome_id   OpenGWAS ID (e.g. "ieu-a-7"   — coronary heart disease).
#' @param p_threshold  Genome-wide significance threshold (default 5e-8).
#' @param clump_r2     LD clumping r^2 ceiling (default 0.001).
#' @param clump_kb     LD clumping window in kb (default 10000).
#' @return Harmonised data frame; downstream `run_mr()` accepts this directly.
load_from_opengwas <- function(exposure_id, outcome_id,
                               p_threshold = 5e-8,
                               clump_r2 = 0.001,
                               clump_kb = 10000) {
    .ensure_packages()
    .print_header(paste("MR data via OpenGWAS:", exposure_id, "->", outcome_id))

    cat("[1/4] extract_instruments() — pulling genome-wide significant SNPs (p <",
        p_threshold, ")\n")
    exposure_dat <- extract_instruments(
        outcomes = exposure_id,
        p1       = p_threshold,
        clump    = TRUE,
        r2       = clump_r2,
        kb       = clump_kb
    )
    if (is.null(exposure_dat) || nrow(exposure_dat) == 0) {
        stop("No instruments found for exposure '", exposure_id, "'. ",
             "Double-check the OpenGWAS ID or relax p_threshold.")
    }
    cat("      retained", nrow(exposure_dat), "instruments after clumping\n\n")

    cat("[2/4] extract_outcome_data() — looking up instruments in outcome GWAS\n")
    outcome_dat <- extract_outcome_data(
        snps     = exposure_dat$SNP,
        outcomes = outcome_id
    )
    if (is.null(outcome_dat) || nrow(outcome_dat) == 0) {
        stop("No outcome data for '", outcome_id, "'. ",
             "The instruments may be absent from that GWAS.")
    }
    cat("      found outcome stats for", nrow(outcome_dat), "SNPs\n\n")

    cat("[3/4] harmonise_data() — aligning effect alleles, dropping ambiguous SNPs\n")
    dat <- harmonise_data(exposure_dat = exposure_dat,
                          outcome_dat  = outcome_dat,
                          action       = 2)
    dat <- dat[dat$mr_keep, , drop = FALSE]
    cat("      kept", nrow(dat), "harmonised SNPs\n\n")
    .assert_min_snps(dat)

    cat("[4/4] summary\n")
    cat("      exposure  :", unique(dat$exposure)[1], "\n")
    cat("      outcome   :", unique(dat$outcome)[1], "\n")
    cat("      instruments:", nrow(dat), "\n")

    cat("\n✓ Data loaded and harmonized successfully! (",
        nrow(dat), " instruments after harmonization)\n", sep = "")
    return(dat)
}

# --- user file entry point ---------------------------------------------------

#' Two-sample MR from user-provided GWAS summary statistics files.
#'
#' Accepts CSV or TSV (auto-detected). Columns can be renamed via the *_col
#' arguments; defaults match this skill's reference columns
#' (SNP, beta, se, pval, effect_allele, other_allele[, eaf]).
#'
#' @param exposure_file        Path to exposure summary statistics.
#' @param outcome_file         Path to outcome summary statistics.
#' @param exposure_name        Display name for the exposure.
#' @param outcome_name         Display name for the outcome.
#' @param sep                  "auto" (default), "," or "\t".
#' @param snp_col,...          Column-name overrides.
#' @param p_threshold,clump_r2,clump_kb  As in load_from_opengwas().
#' @return Harmonised data frame.
load_from_files <- function(exposure_file, outcome_file,
                            exposure_name = "Exposure",
                            outcome_name  = "Outcome",
                            sep = "auto",
                            snp_col           = "SNP",
                            beta_col          = "beta",
                            se_col            = "se",
                            pval_col          = "pval",
                            effect_allele_col = "effect_allele",
                            other_allele_col  = "other_allele",
                            eaf_col           = "eaf",
                            p_threshold = 5e-8,
                            clump_r2    = 0.001,
                            clump_kb    = 10000) {
    .ensure_packages()
    .print_header(paste("MR data from files:", basename(exposure_file),
                        "->", basename(outcome_file)))

    if (sep == "auto") {
        sep <- .detect_sep(exposure_file)
        cat("  auto-detected separator:", ifelse(sep == "\t", "TAB", "COMMA"), "\n")
    }

    required_cols <- c(snp_col, beta_col, se_col, pval_col,
                       effect_allele_col, other_allele_col)

    # --- exposure --------------------------------------------------------
    cat("[1/4] reading exposure\n")
    exp_raw <- utils::read.csv(exposure_file, sep = sep, stringsAsFactors = FALSE)
    missing <- setdiff(required_cols, names(exp_raw))
    if (length(missing) > 0) {
        stop("Exposure file missing required columns: ",
             paste(missing, collapse = ", "),
             "\n  Available columns: ", paste(names(exp_raw), collapse = ", "),
             "\n  Use snp_col / beta_col / ... to remap.")
    }
    exposure_dat <- format_data(
        exp_raw, type = "exposure",
        snp_col = snp_col, beta_col = beta_col, se_col = se_col, pval_col = pval_col,
        effect_allele_col = effect_allele_col, other_allele_col = other_allele_col,
        eaf_col = if (eaf_col %in% names(exp_raw)) eaf_col else NULL,
        phenotype_col = NULL
    )
    exposure_dat$exposure <- exposure_name
    cat("      read", nrow(exposure_dat), "variants;",
        sum(exposure_dat$pval.exposure < p_threshold),
        "below p <", p_threshold, "\n")
    exposure_dat <- exposure_dat[exposure_dat$pval.exposure < p_threshold, ]
    if (nrow(exposure_dat) == 0) {
        stop("No variants below p_threshold = ", p_threshold, ". Relax and retry.")
    }

    # --- clumping --------------------------------------------------------
    cat("[2/4] LD clumping (r^2 <", clump_r2, "in", clump_kb, "kb window)\n")
    exposure_dat <- tryCatch(
        clump_data(exposure_dat, clump_r2 = clump_r2, clump_kb = clump_kb),
        error = function(e) {
            warning("LD clumping failed (", conditionMessage(e),
                    "). Continuing without clumping — LD may inflate effects.",
                    call. = FALSE)
            exposure_dat
        }
    )
    cat("      ", nrow(exposure_dat), "instruments after clumping\n")

    # --- outcome ---------------------------------------------------------
    cat("[3/4] reading outcome and harmonising\n")
    out_raw <- utils::read.csv(outcome_file, sep = sep, stringsAsFactors = FALSE)
    missing_out <- setdiff(required_cols, names(out_raw))
    if (length(missing_out) > 0) {
        stop("Outcome file missing required columns: ",
             paste(missing_out, collapse = ", "))
    }
    outcome_dat <- format_data(
        out_raw, type = "outcome",
        snp_col = snp_col, beta_col = beta_col, se_col = se_col, pval_col = pval_col,
        effect_allele_col = effect_allele_col, other_allele_col = other_allele_col,
        eaf_col = if (eaf_col %in% names(out_raw)) eaf_col else NULL,
        phenotype_col = NULL
    )
    outcome_dat$outcome <- outcome_name
    outcome_dat <- outcome_dat[outcome_dat$SNP %in% exposure_dat$SNP, ]
    cat("      matched", nrow(outcome_dat), "of",
        nrow(exposure_dat), "exposure instruments in outcome GWAS\n")

    # --- harmonise -------------------------------------------------------
    dat <- harmonise_data(exposure_dat = exposure_dat,
                          outcome_dat  = outcome_dat,
                          action       = 2)
    dat <- dat[dat$mr_keep, , drop = FALSE]
    cat("      kept", nrow(dat), "harmonised SNPs\n")
    .assert_min_snps(dat)

    cat("[4/4] done\n")
    cat("\n✓ Data loaded and harmonized successfully! (",
        nrow(dat), " instruments after harmonization)\n", sep = "")
    return(dat)
}

# --- canonical demo ----------------------------------------------------------

#' Demo: LDL cholesterol -> coronary heart disease.
#'
#' Uses OpenGWAS:
#'   ieu-a-300 — LDL cholesterol (Global Lipids Genetics Consortium 2013)
#'   ieu-a-7   — Coronary heart disease (CARDIoGRAMplusC4D)
#'
#' Expected outcome: positive IVW estimate, no directional pleiotropy.
#' This is the historic motivating example for PCSK9 / statin biology.
load_example_data <- function() {
    .print_header("Demo: LDL cholesterol -> coronary heart disease")
    cat("  exposure : LDL-C (ieu-a-300, GLGC 2013)\n")
    cat("  outcome  : CHD   (ieu-a-7, CARDIoGRAMplusC4D)\n")
    cat("  expected : positive causal effect of LDL on CHD risk\n\n")
    load_from_opengwas(exposure_id = "ieu-a-300",
                       outcome_id  = "ieu-a-7")
}
