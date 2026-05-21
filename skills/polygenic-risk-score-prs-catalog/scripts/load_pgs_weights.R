# ============================================================================
# PRS — PGS Catalog search and harmonised scoring file download
# ----------------------------------------------------------------------------
# Public functions:
#   search_pgs_catalog(trait)                          — discover available PGS IDs
#   download_pgs_weights(pgs_id, genome_build, dir)    — fetch one scoring file
#   get_demo_traits()                                  — bundled cardiometabolic panel
#   load_demo_weights(data_dir)                        — download all demo weights
# ============================================================================

suppressPackageStartupMessages({
    library(data.table)
})

if (!requireNamespace("jsonlite", quietly = TRUE)) {
    install.packages("jsonlite")
}

`%or%` <- function(a, b) if (!is.null(a)) a else b

# --- internal: PGS Catalog endpoints ---------------------------------------

.PGSC_REST <- "https://www.pgscatalog.org/rest"
.PGSC_FTP  <- "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores"

# --- internal: column normalisation ----------------------------------------

.PGSC_COLUMN_MAP <- c(
    "chr_name"               = "chr",
    "hm_chr"                 = "chr",
    "chr_position"           = "pos",
    "hm_pos"                 = "pos",
    "effect_allele"          = "effect_allele",
    "other_allele"           = "other_allele",
    "effect_weight"          = "weight",
    "rsID"                   = "rsid",
    "hm_rsID"                = "rsid",
    "allelefrequency_effect" = "eaf"
)

.normalise_columns <- function(dt) {
    current <- names(dt)
    for (i in seq_along(current)) {
        if (current[i] %in% names(.PGSC_COLUMN_MAP)) {
            data.table::setnames(dt, current[i],
                                 .PGSC_COLUMN_MAP[current[i]])
        }
    }
    dt
}

# --- internal: small helpers -----------------------------------------------

.format_count <- function(n) format(n, big.mark = ",")

.skip_header_lines <- function(path, scan_n = 50L) {
    con <- gzfile(path)
    on.exit(close(con))
    lines <- readLines(con, n = scan_n)
    sum(grepl("^#", lines))
}

# --- public: search the PGS Catalog ----------------------------------------

#' Discover available PGS IDs for a trait keyword.
#'
#' Performs two REST hops: trait-search then per-score lookup, capped at 20
#' detail calls for politeness.
#'
#' @param trait Free-text trait name (e.g. "coronary artery disease").
#' @return data.frame with pgs_id, name, trait, variants, method, genome_build, publication.
search_pgs_catalog <- function(trait) {
    cat("PGS Catalog search for '", trait, "'\n", sep = "")

    trait_url <- paste0(.PGSC_REST, "/trait/search?term=",
                        utils::URLencode(trait))
    trait_resp <- jsonlite::fromJSON(trait_url, flatten = TRUE)

    if (length(trait_resp$results) == 0L) {
        cat("  no matching traits\n")
        return(data.frame())
    }

    pgs_ids <- unique(unlist(trait_resp$results$associated_pgs_ids))
    if (length(pgs_ids) == 0L) {
        cat("  traits found but no associated scores\n")
        return(data.frame())
    }

    cat("  ", length(pgs_ids), " score(s) across ",
        nrow(trait_resp$results), " trait term(s)\n", sep = "")

    detail_ids <- head(pgs_ids, 20L)
    rows <- lapply(detail_ids, function(pgs_id) {
        url <- paste0(.PGSC_REST, "/score/", pgs_id)
        tryCatch({
            s <- jsonlite::fromJSON(url, flatten = TRUE)
            data.frame(
                pgs_id       = s$id,
                name         = s$name           %or% NA_character_,
                trait        = s$trait_reported %or% NA_character_,
                variants     = s$variants_number %or% NA_integer_,
                method       = s$method_name    %or% NA_character_,
                genome_build = s$variants_genomebuild %or% NA_character_,
                publication  = paste0(
                    s$publication$firstauthor %or% "Unknown",
                    " (",
                    substr(s$publication$date_publication %or% "", 1, 4),
                    ")"),
                stringsAsFactors = FALSE
            )
        }, error = function(e) NULL)
    })
    rows <- Filter(Negate(is.null), rows)
    if (length(rows) == 0L) {
        cat("  could not fetch score details\n")
        return(data.frame())
    }
    scores <- do.call(rbind, rows)

    cat("  available scores:\n")
    sep <- paste(rep("-", 80), collapse = "")
    cat("  ", sep, "\n", sep = "")
    show_n <- min(nrow(scores), 15L)
    for (i in seq_len(show_n)) {
        cat(sprintf("  %s | %s variants | %s | %s\n",
                    scores$pgs_id[i],
                    .format_count(scores$variants[i]),
                    scores$method[i] %or% "N/A",
                    scores$publication[i]))
    }
    if (nrow(scores) > 15L) cat("  ... and ", nrow(scores) - 15L, " more\n",
                                sep = "")
    cat("  ", sep, "\n\n", sep = "")
    scores
}

# --- public: download one scoring file -------------------------------------

#' Download and parse a harmonised PGS Catalog scoring file.
#'
#' @param pgs_id        e.g. "PGS000018"
#' @param genome_build  "GRCh37" (default) or "GRCh38".
#' @param data_dir      Directory for the gzipped scoring file.
#' @return list(weights = data.table, pgs_id, score_meta = REST payload).
download_pgs_weights <- function(pgs_id,
                                 genome_build = "GRCh37",
                                 data_dir     = "data") {
    cat("  downloading ", pgs_id, " (", genome_build, ")...\n", sep = "")
    dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

    meta_url   <- paste0(.PGSC_REST, "/score/", pgs_id)
    score_meta <- jsonlite::fromJSON(meta_url, flatten = TRUE)
    cat("    score   : ", score_meta$name           %or% pgs_id, "\n",
        sep = "")
    cat("    trait   : ", score_meta$trait_reported %or% "Unknown", "\n",
        sep = "")
    cat("    variants: ", .format_count(score_meta$variants_number %or% 0L),
        "\n", sep = "")

    file_path <- file.path(data_dir,
                           paste0(pgs_id, "_", genome_build, ".txt.gz"))

    if (!file.exists(file_path) || file.size(file_path) < 100L) {
        ftp_url <- paste0(.PGSC_FTP, "/", pgs_id, "/ScoringFiles/Harmonized/",
                          pgs_id, "_hmPOS_", genome_build, ".txt.gz")
        cat("    fetching harmonised scoring file...\n")

        old_timeout <- getOption("timeout")
        options(timeout = 600)
        on.exit(options(timeout = old_timeout), add = TRUE)

        ok <- tryCatch({
            utils::download.file(ftp_url, file_path,
                                 mode = "wb", quiet = TRUE)
            file.exists(file_path) && file.size(file_path) >= 100L
        }, error = function(e) {
            cat("    download failed: ", conditionMessage(e), "\n",
                sep = "")
            FALSE
        })
        if (!ok) {
            stop("Failed to download ", pgs_id, " (", genome_build, "). ",
                 "Retry, or try search_pgs_catalog() for an alternative ID.")
        }
    } else {
        cat("    cached file reused\n")
    }

    skip_n  <- .skip_header_lines(file_path)
    weights <- data.table::fread(file_path, skip = skip_n)
    weights <- .normalise_columns(weights)

    required <- c("chr", "pos", "weight")
    missing  <- setdiff(required, names(weights))
    if (length(missing) > 0L) {
        stop("Scoring file ", pgs_id, " is missing required columns: ",
             paste(missing, collapse = ", "))
    }

    weights <- weights[!is.na(chr) & !is.na(pos) & !is.na(weight)]
    weights$chr    <- suppressWarnings(as.integer(weights$chr))
    weights$pos    <- suppressWarnings(as.integer(weights$pos))
    weights$weight <- as.numeric(weights$weight)
    weights <- weights[!is.na(chr) & !is.na(pos)]

    cat("    ✓ parsed ", .format_count(nrow(weights)),
        " variant weights\n", sep = "")

    list(weights = weights, pgs_id = pgs_id, score_meta = score_meta)
}

# --- public: demo configuration --------------------------------------------

#' Cardiometabolic demo trait panel.
#'
#' @return list of trait records with name, short_name, pgs_id.
get_demo_traits <- function() {
    list(
        list(name = "Coronary Artery Disease",  short_name = "CAD",
             pgs_id = "PGS000018"),
        list(name = "Type 2 Diabetes",          short_name = "T2D",
             pgs_id = "PGS000014"),
        list(name = "LDL Cholesterol",          short_name = "LDL",
             pgs_id = "PGS000062"),
        list(name = "Body Mass Index",          short_name = "BMI",
             pgs_id = "PGS000027"),
        list(name = "Systolic Blood Pressure",  short_name = "SBP",
             pgs_id = "PGS000299")
    )
}

#' Download all demo weights.
#'
#' @param data_dir Directory for cached scoring files.
#' @return Named list keyed by short_name with weights, pgs_id, score_meta, etc.
load_demo_weights <- function(data_dir = "data") {
    cat("=== Loading PGS Catalog weights for cardiometabolic panel ===\n\n")
    traits   <- get_demo_traits()
    weights  <- list()
    failures <- character(0)

    for (trait in traits) {
        cat("[", trait$short_name, "] ", trait$name,
            " (", trait$pgs_id, ")\n", sep = "")
        tryCatch({
            res <- download_pgs_weights(trait$pgs_id, data_dir = data_dir)
            weights[[trait$short_name]] <- list(
                weights    = res$weights,
                pgs_id     = res$pgs_id,
                score_meta = res$score_meta,
                trait_name = trait$name,
                short_name = trait$short_name
            )
        }, error = function(e) {
            cat("    ✖ FAILED: ", conditionMessage(e), "\n", sep = "")
            cat("    Try search_pgs_catalog('", trait$name,
                "') for an alternative ID.\n", sep = "")
            failures <<- c(failures, trait$short_name)
        })
        cat("\n")
    }

    n_loaded <- length(weights)
    n_total  <- n_loaded + length(failures)
    cat("✓ PGS Catalog weights loaded: ", n_loaded, "/", n_total,
        " traits\n", sep = "")
    if (length(failures) > 0L) {
        cat("✖ Failed traits: ", paste(failures, collapse = ", "), "\n",
            sep = "")
    }
    weights
}
