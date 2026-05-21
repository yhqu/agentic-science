# load_gse128959.R
# Download and preprocess GSE128959 (bladder cancer recurrence) for the
# disease-progression demo. Writes:
#   <out_dir>/gse128959_expression.csv
#   <out_dir>/gse128959_metadata.csv
#
# Usage: Rscript load_gse128959.R <out_dir>

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) > 0L) args[1] else "data"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

options(repos = c(CRAN = "https://cloud.r-project.org"))

.ensure_pkg <- function(pkg, bioc = FALSE) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        if (bioc) {
            if (!requireNamespace("BiocManager", quietly = TRUE)) {
                install.packages("BiocManager")
            }
            BiocManager::install(pkg, update = FALSE, ask = FALSE)
        } else {
            install.packages(pkg)
        }
    }
}

.ensure_pkg("BiocManager")
.ensure_pkg("GEOquery", bioc = TRUE)
.ensure_pkg("sva", bioc = TRUE)

suppressPackageStartupMessages({
    library(GEOquery)
    library(sva)
})

cat("Downloading GSE128959 (microarray, ~5 MB)...\n")
gset <- GEOquery::getGEO("GSE128959", GSEMatrix = TRUE, AnnotGPL = TRUE)[[1]]

expr <- as.data.frame(Biobase::exprs(gset))
pdata <- Biobase::pData(gset)

if (!"sample_id" %in% colnames(pdata)) pdata$sample_id <- rownames(pdata)
patient_col <- grep("subject|patient", colnames(pdata), value = TRUE,
                    ignore.case = TRUE)
time_col    <- grep("time|day|month|week",  colnames(pdata), value = TRUE,
                    ignore.case = TRUE)
batch_col   <- grep("batch",                colnames(pdata), value = TRUE,
                    ignore.case = TRUE)

if (length(patient_col) == 0L) patient_col <- "title"
if (length(time_col)    == 0L) time_col    <- "characteristics_ch1.1"
patient_col <- patient_col[1]
time_col    <- time_col[1]

metadata <- data.frame(
    sample_id  = pdata$sample_id,
    patient_id = as.character(pdata[[patient_col]]),
    timepoint  = suppressWarnings(as.numeric(gsub("[^0-9.]", "", pdata[[time_col]]))),
    stringsAsFactors = FALSE
)

if (length(batch_col) > 0L) {
    metadata$batch <- as.character(pdata[[batch_col[1]]])
    cat("Applying ComBat batch correction...\n")
    mod <- model.matrix(~1, data = metadata)
    expr <- sva::ComBat(dat = as.matrix(expr),
                        batch = metadata$batch,
                        mod = mod,
                        par.prior = TRUE, prior.plots = FALSE)
    expr <- as.data.frame(expr)
}

write.csv(expr,
          file = file.path(out_dir, "gse128959_expression.csv"),
          row.names = TRUE)
write.csv(metadata,
          file = file.path(out_dir, "gse128959_metadata.csv"),
          row.names = FALSE)

cat(sprintf("okay wrote %d features x %d samples to %s\n",
            nrow(expr), ncol(expr),
            file.path(out_dir, "gse128959_expression.csv")))
cat(sprintf("okay wrote metadata for %d samples (%d patients)\n",
            nrow(metadata), length(unique(metadata$patient_id))))
