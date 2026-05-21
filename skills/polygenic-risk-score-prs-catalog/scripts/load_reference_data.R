# ============================================================================
# PRS — reference panel ingestion (1000 Genomes Phase 3 + super-population
# labels)
# ----------------------------------------------------------------------------
# Public function:
#   load_reference_data(data_dir = "data")
#
# Returns: list(obj_bigsnp, pop_labels, geno_prefix, data_dir)
# ============================================================================

`%or%` <- function(a, b) if (!is.null(a)) a else b

# --- package bootstrap ------------------------------------------------------

.ensure_packages <- function() {
    if (length(getOption("repos")) == 0L ||
        identical(unname(getOption("repos")["CRAN"]), "@CRAN@")) {
        options(repos = c(CRAN = "https://cloud.r-project.org"))
    }
    if (!requireNamespace("remotes", quietly = TRUE)) {
        install.packages("remotes")
    }
    if (!requireNamespace("bigsnpr", quietly = TRUE)) {
        message("Installing bigsnpr from GitHub (may take a few minutes)...")
        remotes::install_github("privefl/bigsnpr")
    }
    for (pkg in c("data.table", "R.utils", "dplyr", "jsonlite")) {
        if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
    }
    suppressPackageStartupMessages({
        library(bigsnpr)
        library(bigstatsr)
        library(data.table)
        library(dplyr)
    })
    cat("✓ Required packages loaded\n")
    invisible(TRUE)
}

# --- private: ensure PLINK files are on disk and indexed --------------------

.locate_or_download_1000G <- function(data_dir) {
    bed_prefix <- file.path(data_dir, "1000G_phase3")
    rds_path   <- paste0(bed_prefix, ".rds")
    bed_path   <- paste0(bed_prefix, ".bed")

    if (file.exists(rds_path)) {
        cat("  1000 Genomes already indexed at ", rds_path, "\n", sep = "")
        return(bed_prefix)
    }
    if (file.exists(bed_path)) {
        cat("  PLINK files present, building bigsnpr index...\n")
        bigsnpr::snp_readBed(bed_path)
        cat("  ✓ index ready\n")
        return(bed_prefix)
    }

    # Look for any pre-existing 1000 Genomes download in the data dir.
    candidates <- list.files(data_dir, pattern = "1000G.*\\.bed$",
                             full.names = TRUE)
    if (length(candidates) > 0L) {
        base <- tools::file_path_sans_ext(candidates[[1L]])
        cat("  Found existing PLINK trio at ", base, ", linking...\n",
            sep = "")
        for (ext in c(".bed", ".bim", ".fam")) {
            src <- paste0(base, ext); dst <- paste0(bed_prefix, ext)
            if (file.exists(src) && !file.exists(dst)) file.copy(src, dst)
        }
        if (file.exists(paste0(bed_prefix, ".bed"))) {
            bigsnpr::snp_readBed(paste0(bed_prefix, ".bed"))
            cat("  ✓ index ready\n")
            return(bed_prefix)
        }
    }

    cat("  Downloading 1000 Genomes Phase 3 (~3 GB, 5–10 minutes)...\n")
    cat("  2,490 individuals from 26 populations / 5 super-populations\n")

    old_timeout <- getOption("timeout")
    options(timeout = 900)
    on.exit(options(timeout = old_timeout), add = TRUE)

    tryCatch({
        bigsnpr::download_1000G(data_dir)
        bed_files <- list.files(data_dir, pattern = "\\.bed$",
                                full.names = TRUE)
        if (length(bed_files) > 0L) {
            base <- tools::file_path_sans_ext(bed_files[[1L]])
            for (ext in c(".bed", ".bim", ".fam")) {
                src <- paste0(base, ext); dst <- paste0(bed_prefix, ext)
                if (file.exists(src) && !file.exists(dst)) file.rename(src, dst)
            }
        }
        bigsnpr::snp_readBed(paste0(bed_prefix, ".bed"))
        cat("  ✓ index ready\n")
    }, error = function(e) {
        cat("  bigsnpr::download_1000G() failed: ",
            conditionMessage(e), "\n", sep = "")
        cat("  Workaround: drop a PLINK trio into ", data_dir,
            " manually and rerun.\n", sep = "")
        stop("Reference genotype download failed.", call. = FALSE)
    })

    bed_prefix
}

# --- private: super-population labels ---------------------------------------

.fetch_population_labels <- function(fam_path) {
    panel_url <- paste0(
        "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/",
        "20130502/integrated_call_samples_v3.20130502.ALL.panel"
    )
    old_timeout <- getOption("timeout")
    options(timeout = 120)
    on.exit(options(timeout = old_timeout), add = TRUE)

    tryCatch({
        panel <- data.table::fread(panel_url, fill = TRUE, header = FALSE)
        if (ncol(panel) < 4L) stop("Unexpected panel format")
        panel <- panel[, 1:4]
        data.table::setnames(panel, c("sample", "pop", "super_pop", "gender"))
        panel <- panel[sample != "sample"]

        fam <- data.table::fread(fam_path, header = FALSE)
        data.table::setnames(fam,
            c("FID", "IID", "PAT", "MAT", "SEX", "PHENO"))

        labels <- merge(
            fam[, .(IID)],
            panel[, .(IID = sample, population = pop,
                      super_population = super_pop)],
            by = "IID", all.x = TRUE
        )

        n_lab    <- sum(!is.na(labels$population))
        n_pops   <- length(unique(labels$population[!is.na(labels$population)]))
        n_super  <- length(unique(
            labels$super_population[!is.na(labels$super_population)]))
        cat("  labels: ", n_lab, " individuals / ", n_pops,
            " populations / ", n_super, " super-populations\n", sep = "")
        labels
    }, error = function(e) {
        cat("  ⚠ population labels unavailable (",
            conditionMessage(e), ") — continuing without\n", sep = "")
        NULL
    })
}

# --- public: master loader --------------------------------------------------

#' Download (or reuse) 1000 Genomes Phase 3 + ancestry labels.
#'
#' @param data_dir Directory where genotype files live (default "data").
#' @return list with obj_bigsnp, pop_labels, geno_prefix, data_dir.
load_reference_data <- function(data_dir = "data") {
    cat("=== Loading 1000 Genomes reference panel ===\n\n")
    .ensure_packages()
    dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

    cat("[1/2] genotypes\n")
    geno_prefix <- .locate_or_download_1000G(data_dir)

    cat("\n[2/2] population labels\n")
    pop_labels <- .fetch_population_labels(paste0(geno_prefix, ".fam"))

    obj_bigsnp <- bigsnpr::snp_attach(paste0(geno_prefix, ".rds"))
    n_samples  <- nrow(obj_bigsnp$fam)
    n_variants <- ncol(obj_bigsnp$genotypes)

    cat("\n✓ Reference data loaded successfully (",
        format(n_variants, big.mark = ","), " variants, ",
        n_samples, " individuals)\n", sep = "")
    cat("  cohort: 1000 Genomes Phase 3 (5 super-populations)\n")

    list(
        obj_bigsnp  = obj_bigsnp,
        pop_labels  = pop_labels,
        geno_prefix = geno_prefix,
        data_dir    = data_dir
    )
}
