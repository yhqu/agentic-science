# run_ora.R
# Over-Representation Analysis across KEGG, Reactome, GO, and MSigDB Hallmark
# using clusterProfiler.
#
# Inputs (function args):
#   - gene_list      character vector of gene IDs (Entrez)
#   - universe       character vector of all tested gene IDs (Entrez)
#   - organism       "hsa" (human), "mmu" (mouse), etc.
#   - org_db         org.*.eg.db OrgDb object
#   - direction      optional column for up/down split if a data.frame is supplied
# Outputs:
#   - list with components for each database queried.

.req <- function(pkg, bioc = TRUE) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Install %s with %s::install('%s').",
                 pkg, if (bioc) "BiocManager" else "install.packages", pkg),
         call. = FALSE)
  }
}

#' Convert gene symbols to Entrez IDs with success rate reporting
#'
#' @param symbols Character vector of HGNC gene symbols
#' @param org_db An OrgDb object (e.g., org.Hs.eg.db)
#' @return Data frame with SYMBOL and ENTREZID columns; unmapped symbols dropped.
symbols_to_entrez <- function(symbols, org_db) {
  .req("clusterProfiler")
  mapping <- clusterProfiler::bitr(symbols, fromType = "SYMBOL",
                                   toType = "ENTREZID", OrgDb = org_db)
  rate <- 100 * nrow(mapping) / length(symbols)
  message(sprintf("Mapped %d of %d symbols (%.1f%%)",
                  nrow(mapping), length(symbols), rate))
  if (rate < 90)
    message("Conversion rate < 90%. Investigate symbol freshness (HUGO updates).")
  mapping
}

#' Run ORA against KEGG
#'
#' @param gene_list Entrez IDs of interest
#' @param universe Entrez IDs of all tested genes (BACKGROUND)
#' @param organism KEGG organism code ("hsa", "mmu", ...)
#' @param p_cutoff Adjusted p threshold (default 0.05)
ora_kegg <- function(gene_list, universe, organism = "hsa", p_cutoff = 0.05) {
  .req("clusterProfiler")
  res <- clusterProfiler::enrichKEGG(
    gene = gene_list, universe = universe, organism = organism,
    keyType = "kegg", pvalueCutoff = p_cutoff, pAdjustMethod = "BH"
  )
  cat(sprintf("✓ KEGG ORA completed: %d significant pathways\n",
              if (is.null(res)) 0 else nrow(as.data.frame(res))))
  res
}

#' Run ORA against Reactome
#'
#' @param gene_list Entrez IDs of interest
#' @param universe Entrez IDs of all tested genes
#' @param organism Reactome species ("human","mouse", ...)
#' @param p_cutoff Adjusted p threshold (default 0.05)
ora_reactome <- function(gene_list, universe, organism = "human",
                         p_cutoff = 0.05) {
  .req("ReactomePA")
  res <- ReactomePA::enrichPathway(
    gene = gene_list, universe = universe, organism = organism,
    pvalueCutoff = p_cutoff, pAdjustMethod = "BH", readable = TRUE
  )
  cat(sprintf("✓ Reactome ORA completed: %d significant pathways\n",
              if (is.null(res)) 0 else nrow(as.data.frame(res))))
  res
}

#' Run ORA against GO Biological Process
#'
#' @param gene_list Entrez IDs of interest
#' @param universe Entrez IDs of all tested genes
#' @param org_db OrgDb object
#' @param ont GO sub-ontology: "BP","MF","CC"
#' @param p_cutoff Adjusted p threshold (default 0.05)
ora_go <- function(gene_list, universe, org_db, ont = "BP", p_cutoff = 0.05) {
  .req("clusterProfiler")
  res <- clusterProfiler::enrichGO(
    gene = gene_list, universe = universe, OrgDb = org_db,
    ont = ont, pvalueCutoff = p_cutoff, pAdjustMethod = "BH", readable = TRUE
  )
  cat(sprintf("✓ GO %s ORA completed: %d significant terms\n",
              ont, if (is.null(res)) 0 else nrow(as.data.frame(res))))
  res
}

#' Run ORA against MSigDB Hallmark (or other category)
#'
#' @param gene_list Entrez IDs of interest
#' @param universe Entrez IDs of all tested genes
#' @param species "Homo sapiens" or "Mus musculus", etc.
#' @param category "H" (Hallmark), "C2", "C5", ...
#' @param p_cutoff Adjusted p threshold (default 0.05)
ora_msigdb <- function(gene_list, universe, species = "Homo sapiens",
                       category = "H", p_cutoff = 0.05) {
  .req("clusterProfiler"); .req("msigdbr", bioc = FALSE)
  m_df <- msigdbr::msigdbr(species = species, category = category)
  term2gene <- m_df[, c("gs_name", "entrez_gene")]
  res <- clusterProfiler::enricher(
    gene = gene_list, universe = universe, TERM2GENE = term2gene,
    pvalueCutoff = p_cutoff, pAdjustMethod = "BH"
  )
  cat(sprintf("✓ MSigDB %s ORA completed: %d significant sets\n",
              category, if (is.null(res)) 0 else nrow(as.data.frame(res))))
  res
}

#' Run ORA across all standard databases, returning a list
#'
#' @param gene_list Entrez IDs of interest
#' @param universe Entrez IDs of all tested genes
#' @param org_db OrgDb object
#' @param organism_kegg KEGG organism code
#' @param species_msigdb MSigDB species string
#' @param p_cutoff Adjusted p threshold
run_ora_all <- function(gene_list, universe, org_db,
                        organism_kegg = "hsa",
                        species_msigdb = "Homo sapiens",
                        p_cutoff = 0.05) {
  list(
    kegg     = tryCatch(ora_kegg(gene_list, universe, organism_kegg, p_cutoff),
                        error = function(e) { message(e$message); NULL }),
    reactome = tryCatch(ora_reactome(gene_list, universe,
                                     organism = sub("hsa","human",
                                                    sub("mmu","mouse",organism_kegg)),
                                     p_cutoff),
                        error = function(e) { message(e$message); NULL }),
    go_bp    = tryCatch(ora_go(gene_list, universe, org_db, "BP", p_cutoff),
                        error = function(e) { message(e$message); NULL }),
    go_mf    = tryCatch(ora_go(gene_list, universe, org_db, "MF", p_cutoff),
                        error = function(e) { message(e$message); NULL }),
    hallmark = tryCatch(ora_msigdb(gene_list, universe, species_msigdb, "H",
                                   p_cutoff),
                        error = function(e) { message(e$message); NULL })
  )
}

#' Save ORA results (CSV per database, plus RDS of the full list)
save_ora_results <- function(results, output_dir = "ora_results") {
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  for (db in names(results)) {
    if (!is.null(results[[db]])) {
      df <- as.data.frame(results[[db]])
      csv <- file.path(output_dir, sprintf("ora_%s.csv", db))
      utils::write.csv(df, csv, row.names = FALSE)
      message(sprintf("  wrote %s", csv))
    }
  }
  rds <- file.path(output_dir, "ora_results.rds")
  saveRDS(results, rds)
  cat(sprintf("✓ ORA results saved: %s\n", rds))
}
