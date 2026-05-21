# load_example_data.R
# Demo datasets + user-data loader for the survival pipeline.
#
# Exposes:
#   load_example_data(dataset = "tcga_brca" | "lung", data_dir = "data")
#   load_user_data(file_path, time_col, event_col, strata_col = NULL, sep = ",")
#
# Both helpers return a list with: clinical, event_col, time_col, strata_col,
# dataset_name, description, report_context.

options(repos = c(CRAN = "https://cloud.r-project.org"))

.ensure_bioc <- function(pkg) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        if (!requireNamespace("BiocManager", quietly = TRUE)) {
            install.packages("BiocManager")
        }
        cat(sprintf("  Installing %s via BiocManager...\n", pkg))
        BiocManager::install(pkg, ask = FALSE, update = FALSE)
    }
}

# ---------- TCGA BRCA ----------

load_tcga_brca <- function(data_dir = "data") {
    cat("\n=== Loading TCGA BRCA survival data ===\n\n")
    if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

    cache_path <- file.path(data_dir, "tcga_brca_survival.rds")
    if (file.exists(cache_path)) {
        cat("  Reading from cache...\n")
        out <- readRDS(cache_path)
        cat("okay TCGA BRCA data loaded successfully!\n")
        cat(sprintf("  Samples: %d\n", nrow(out$clinical)))
        cat(sprintf("  Events:  %d\n", sum(out$clinical$event, na.rm = TRUE)))
        return(out)
    }

    .ensure_bioc("RTCGA.clinical")
    cat("  Extracting BRCA clinical data...\n")
    library(RTCGA.clinical)
    data("BRCA.clinical", package = "RTCGA.clinical", envir = environment())
    raw <- BRCA.clinical

    vital <- tolower(trimws(raw$patient.vital_status))
    event <- ifelse(vital == "dead", 1L, 0L)

    days_death <- suppressWarnings(as.numeric(raw$patient.days_to_death))
    days_fu    <- suppressWarnings(as.numeric(raw$patient.days_to_last_followup))
    time_days  <- ifelse(!is.na(days_death) & event == 1L, days_death, days_fu)
    time_years <- time_days / 365.25

    age <- suppressWarnings(as.numeric(raw$patient.age_at_initial_pathologic_diagnosis))
    stage_raw <- tolower(trimws(raw$patient.stage_event.pathologic_stage))
    stage <- .classify_stage(stage_raw)

    er  <- .clean_receptor(raw$patient.breast_carcinoma_estrogen_receptor_status)
    pr  <- .clean_receptor(raw$patient.breast_carcinoma_progesterone_receptor_status)
    her <- .clean_receptor(raw$patient.lab_proc_her2_neu_immunohistochemistry_receptor_status)
    mol_subtype <- .derive_subtype(er, pr, her)

    clinical <- data.frame(
        sample_id   = raw$patient.bcr_patient_barcode,
        time_years  = time_years,
        event       = event,
        age         = age,
        age_group   = cut(age, breaks = c(0, 50, 65, Inf),
                          labels = c("<50", "50-65", ">65")),
        stage       = stage,
        er_status   = er,
        pr_status   = pr,
        her2_status = her,
        mol_subtype = mol_subtype,
        stringsAsFactors = FALSE
    )

    clinical <- clinical[!is.na(clinical$time_years) &
                             !is.na(clinical$event) &
                             clinical$time_years > 0, ]

    out <- list(
        clinical     = clinical,
        event_col    = "event",
        time_col     = "time_years",
        strata_col   = "mol_subtype",
        dataset_name = "TCGA BRCA",
        description  = sprintf("TCGA Breast Cancer - %d patients, %d events (%d%% event rate)",
                               nrow(clinical), sum(clinical$event),
                               round(100 * mean(clinical$event))),
        report_context = list(
            disease    = "Breast Invasive Carcinoma",
            source     = "The Cancer Genome Atlas (TCGA)",
            citation   = "Cancer Genome Atlas Network. Nature 2012;490:61-70",
            endpoints  = "Overall survival (OS)",
            covariates = c("age", "stage", "ER status", "PR status",
                           "HER2 status", "molecular subtype"),
            notes      = paste(
                "Molecular subtypes derived from receptor status:",
                "HR+/HER2- (Luminal A-like), HR+/HER2+ (Luminal B-like),",
                "HER2+ (HER2-enriched), Triple Negative (Basal-like)")
        )
    )

    saveRDS(out, cache_path)
    cat(sprintf("  Cached to %s\n", cache_path))

    cat("okay TCGA BRCA data loaded successfully!\n")
    cat(sprintf("  Samples: %d\n", nrow(clinical)))
    cat(sprintf("  Events:  %d (%d%% event rate)\n",
                sum(clinical$event), round(100 * mean(clinical$event))))
    cat(sprintf("  Median observation time: %.1f years\n",
                median(clinical$time_years)))

    out
}

# ---------- NCCTG lung ----------

load_lung_example <- function() {
    cat("\n=== Loading NCCTG lung cancer data ===\n\n")
    library(survival)
    lung_data <- survival::lung

    clinical <- data.frame(
        sample_id           = sprintf("LUNG_%03d", seq_len(nrow(lung_data))),
        time_years          = lung_data$time / 365.25,
        event               = lung_data$status - 1L,  # 1/2 -> 0/1
        age                 = lung_data$age,
        age_group           = cut(lung_data$age, breaks = c(0, 60, 70, Inf),
                                  labels = c("<60", "60-70", ">70")),
        sex                 = factor(lung_data$sex, levels = 1:2,
                                     labels = c("Male", "Female")),
        ecog_ps             = factor(lung_data$ph.ecog, levels = 0:4,
                                     labels = c("Asymptomatic", "Symptomatic-ambulatory",
                                                "In bed <50%", "In bed >50%", "Bedridden")),
        karnofsky_physician = lung_data$ph.karno,
        karnofsky_patient   = lung_data$pat.karno,
        calories            = lung_data$meal.cal,
        weight_loss         = lung_data$wt.loss,
        stringsAsFactors = FALSE
    )
    clinical <- clinical[!is.na(clinical$time_years) &
                             !is.na(clinical$event) &
                             clinical$time_years > 0, ]

    out <- list(
        clinical     = clinical,
        event_col    = "event",
        time_col     = "time_years",
        strata_col   = "sex",
        dataset_name = "NCCTG Lung",
        description  = sprintf("NCCTG Lung Cancer - %d patients, %d events (%d%% event rate)",
                               nrow(clinical), sum(clinical$event),
                               round(100 * mean(clinical$event))),
        report_context = list(
            disease    = "Advanced Lung Cancer",
            source     = "North Central Cancer Treatment Group (NCCTG)",
            citation   = "Loprinzi CL, et al. J Clin Oncol. 1994;12:601-607",
            endpoints  = "Overall survival (OS)",
            covariates = c("age", "sex", "ECOG performance status", "Karnofsky"),
            notes      = "Performance status is the dominant prognostic factor."
        )
    )

    cat("okay NCCTG Lung data loaded successfully!\n")
    cat(sprintf("  Samples: %d\n", nrow(clinical)))
    cat(sprintf("  Events:  %d (%d%% event rate)\n",
                sum(clinical$event), round(100 * mean(clinical$event))))
    cat(sprintf("  Median observation time: %.1f years\n",
                median(clinical$time_years)))
    out
}

# ---------- router ----------

load_example_data <- function(dataset = "tcga_brca", data_dir = "data") {
    switch(dataset,
           tcga_brca = load_tcga_brca(data_dir),
           lung      = load_lung_example(),
           stop(sprintf("Unknown dataset '%s'. Use 'tcga_brca' or 'lung'.", dataset)))
}

# ---------- user data ----------

load_user_data <- function(file_path, time_col, event_col,
                           strata_col = NULL, sep = ",") {
    cat("\n=== Loading user clinical data ===\n\n")
    if (!file.exists(file_path)) stop(sprintf("File not found: %s", file_path))
    clinical <- read.csv(file_path, stringsAsFactors = FALSE, sep = sep)
    cat(sprintf("  Loaded %d rows x %d cols\n", nrow(clinical), ncol(clinical)))

    if (!time_col %in% colnames(clinical)) {
        stop(sprintf("Time column '%s' not found. Available: %s",
                     time_col, paste(colnames(clinical), collapse = ", ")))
    }
    if (!event_col %in% colnames(clinical)) {
        stop(sprintf("Event column '%s' not found. Available: %s",
                     event_col, paste(colnames(clinical), collapse = ", ")))
    }

    clinical[[time_col]]  <- as.numeric(clinical[[time_col]])
    clinical[[event_col]] <- as.integer(clinical[[event_col]])

    if (any(clinical[[time_col]] < 0, na.rm = TRUE)) {
        warning("Negative survival times detected - check encoding.")
    }
    if (!all(clinical[[event_col]] %in% c(0L, 1L), na.rm = TRUE)) {
        warning(sprintf("Event column should be 0/1. Found: %s",
                        paste(unique(clinical[[event_col]]), collapse = ", ")))
    }
    if (!"sample_id" %in% colnames(clinical)) {
        clinical$sample_id <- sprintf("S_%d", seq_len(nrow(clinical)))
    }

    out <- list(
        clinical     = clinical,
        event_col    = event_col,
        time_col     = time_col,
        strata_col   = strata_col,
        dataset_name = basename(file_path),
        description  = sprintf("%s - %d patients, %d events",
                               basename(file_path), nrow(clinical),
                               sum(clinical[[event_col]], na.rm = TRUE)),
        report_context = list(
            disease    = "User-provided clinical data",
            source     = file_path,
            endpoints  = sprintf("User-defined: %s", event_col),
            covariates = setdiff(colnames(clinical),
                                 c(time_col, event_col, "sample_id"))
        )
    )

    cat("okay User data loaded successfully!\n")
    cat(sprintf("  Samples: %d, events: %d\n",
                nrow(clinical), sum(clinical[[event_col]], na.rm = TRUE)))
    out
}

# ---------- helpers ----------

.classify_stage <- function(stage_raw) {
    out <- rep(NA_character_, length(stage_raw))
    out[grepl("stage iv",   stage_raw)] <- "Stage IV"
    out[grepl("stage iii",  stage_raw) & !grepl("stage iv", stage_raw)] <- "Stage III"
    out[grepl("stage ii",   stage_raw) & !grepl("stage iii|stage iv", stage_raw)] <- "Stage II"
    out[grepl("stage i",    stage_raw) & !grepl("stage ii|stage iii|stage iv", stage_raw)] <- "Stage I"
    out
}

.clean_receptor <- function(x) {
    x <- tolower(trimws(x))
    out <- rep(NA_character_, length(x))
    out[x == "positive"] <- "Positive"
    out[x == "negative"] <- "Negative"
    out[x %in% c("indeterminate", "equivocal")] <- "Equivocal"
    out
}

.derive_subtype <- function(er, pr, her) {
    ifelse(
        er == "Negative" & pr == "Negative" & her == "Negative",
        "Triple Negative",
        ifelse(
            her == "Positive" & er == "Negative" & pr == "Negative",
            "HER2+",
            ifelse(
                er == "Positive" | pr == "Positive",
                ifelse(her == "Positive", "HR+/HER2+", "HR+/HER2-"),
                NA_character_
            )
        )
    )
}
