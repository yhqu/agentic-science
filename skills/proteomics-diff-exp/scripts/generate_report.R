# generate_report.R
# Build a PDF report from the limma+DEqMS results using rmarkdown.
# Returns NULL if rmarkdown or LaTeX are missing; otherwise the PDF path.

#' Render a PDF report summarising a DEqMS run
#'
#' @param deqms_results    Results data.frame from basic_workflow.R
#' @param metadata         Sample metadata data.frame
#' @param comparison_name  Label for the contrast (e.g., "miR372-ctrl")
#' @param output_dir       Directory containing plots and where the PDF goes
#' @param n_proteins       Total proteins tested (inferred from `deqms_results` if NULL)
#' @param padj_threshold   Adjusted p-value cutoff for the significant call
#' @param lfc_threshold    |log2FC| cutoff for the significant call
#' @return character path to the rendered PDF, or NULL if it could not be built
#' @export
generate_report <- function(deqms_results, metadata,
                            comparison_name = "Treatment vs Control",
                            output_dir = "results",
                            n_proteins = NULL,
                            padj_threshold = 0.05,
                            lfc_threshold = 0.58) {

    if (!requireNamespace("rmarkdown", quietly = TRUE)) {
        cat("   rmarkdown not installed — install.packages('rmarkdown')\n")
        return(NULL)
    }

    has_latex <- nzchar(Sys.which("xelatex")) || nzchar(Sys.which("pdflatex"))
    if (!has_latex && requireNamespace("tinytex", quietly = TRUE)) {
        has_latex <- tinytex::is_tinytex()
    }
    if (!has_latex) {
        cat("   No LaTeX backend found — tinytex::install_tinytex()\n")
        return(NULL)
    }

    cat("   Rendering PDF report...\n")

    if (is.null(n_proteins)) n_proteins <- nrow(deqms_results)
    n_sig  <- sum(deqms_results$sca.adj.pval < padj_threshold &
                      abs(deqms_results$logFC) > lfc_threshold, na.rm = TRUE)
    n_up   <- sum(deqms_results$sca.adj.pval < padj_threshold &
                      deqms_results$logFC >  lfc_threshold, na.rm = TRUE)
    n_down <- sum(deqms_results$sca.adj.pval < padj_threshold &
                      deqms_results$logFC < -lfc_threshold, na.rm = TRUE)
    conditions <- paste(levels(metadata$condition), collapse = ", ")

    top20 <- head(deqms_results[order(deqms_results$sca.adj.pval), ], 20)

    rmd <- sprintf('---
title: "Proteomics Differential Expression Report"
subtitle: "limma + DEqMS Analysis"
date: "%s"
output:
  pdf_document:
    toc: true
    toc_depth: 2
    number_sections: true
geometry: margin=1in
---

```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE)
```

# Summary

- **Comparison:** %s
- **Proteins tested:** %s
- **Significant (DEqMS q < %g, |log2FC| > %.2f):** %d (%d up, %d down)
- **Samples:** %d
- **Conditions:** %s

# Methods

Differential expression was assessed with the limma framework, augmented by
DEqMS spectra-count-aware empirical Bayes moderation. PSM-level intensities
were aggregated to protein level with `DEqMS::medianSweeping`. Proteins missing
in more than half of every condition were dropped; remaining NAs were imputed
with MinProb (low-intensity Gaussian draw). Intensities were median-centered
per sample, then fed into `lmFit` -> `contrasts.fit` -> `eBayes`. Finally,
`spectraCounteBayes` shrunk per-protein variance toward a trend fit on PSM
count, giving the DEqMS-adjusted p-values reported below.

R version: `r paste(R.version$major, R.version$minor, sep = ".")`.

# Results

## Top 20 differentially expressed proteins

',
        format(Sys.Date(), "%B %d, %Y"),
        comparison_name,
        format(n_proteins, big.mark = ","),
        padj_threshold, lfc_threshold,
        n_sig, n_up, n_down,
        nrow(metadata), conditions)

    rmd <- paste0(rmd, "```{r top}\n",
                  "top20 <- data.frame(\n",
                  "  Protein   = c(", paste(sprintf('"%s"', top20$protein), collapse = ", "), "),\n",
                  "  logFC     = c(", paste(sprintf("%.3f", top20$logFC), collapse = ", "), "),\n",
                  "  DEqMS_q   = c(", paste(sprintf('"%s"', formatC(top20$sca.adj.pval, format = "e", digits = 2)), collapse = ", "), "),\n",
                  "  PSM_count = c(", paste(top20$count, collapse = ", "), ")\n",
                  ")\n",
                  "knitr::kable(top20, caption = 'Top 20 proteins by DEqMS adjusted p-value')\n",
                  "```\n\n")

    figure_map <- c(
        volcano_plot.png                 = "Volcano plot — red up-regulated, blue down-regulated.",
        ma_plot.png                      = "MA plot — log fold change vs. mean expression.",
        pca_plot.png                     = "PCA of normalized abundances coloured by condition.",
        intensity_distribution.png       = "Sample intensity distributions before vs. after normalization.",
        sample_correlation_heatmap.png   = "Sample correlation (Pearson) with cell labels.",
        missing_values_heatmap.png       = "Missing-value pattern across the most-sparse 200 proteins.",
        variance_psm_plot.png            = "Protein variance versus PSM count — the DEqMS trend diagnostic."
    )

    rmd <- paste0(rmd, "## Figures\n\n")
    for (fname in names(figure_map)) {
        fpath <- file.path(output_dir, fname)
        if (file.exists(fpath)) {
            abs_path <- normalizePath(fpath, winslash = "/")
            rmd <- paste0(rmd,
                "```{r out.width='100%', fig.cap=\"", figure_map[[fname]], "\"}\n",
                "knitr::include_graphics('", abs_path, "')\n",
                "```\n\n")
        }
    }

    rmd <- paste0(rmd, sprintf('
# Conclusions

- **%d proteins** were significantly differentially expressed (DEqMS q < %g,
  |log2FC| > %.2f) for the contrast **%s**.
- **%d** were upregulated and **%d** downregulated.
- The DEqMS step rebalances significance against PSM count, so proteins seen
  by many spectra carry more statistical weight than singly-observed ones.

## Caveats

- MinProb imputation assumes the missing-not-at-random model — almost always
  correct for MS proteomics, but worth confirming on your data.
- Confirm hits with orthogonal assays (western blot, targeted MS) before
  publishing biological claims.

# References

1. Zhu Y et al. DEqMS. *Mol Cell Proteomics*. 2020;19(6):1047-1057.
2. Ritchie ME et al. limma. *Nucleic Acids Res*. 2015;43(7):e47.
',
        n_sig, padj_threshold, lfc_threshold, comparison_name, n_up, n_down))

    rmd_path <- file.path(output_dir, "analysis_report.Rmd")
    writeLines(rmd, rmd_path)

    pdf_path <- file.path(output_dir, "analysis_report.pdf")
    rendered <- tryCatch({
        rmarkdown::render(rmd_path,
                          output_file = basename(pdf_path),
                          output_dir = output_dir,
                          quiet = TRUE)
        file.remove(rmd_path)
        cleanup <- list.files(output_dir, pattern = "\\.(tex|log|aux)$", full.names = TRUE)
        if (length(cleanup) > 0) file.remove(cleanup)
        TRUE
    }, error = function(e) {
        cat(sprintf("   PDF render failed: %s\n", conditionMessage(e)))
        if (file.exists(rmd_path)) file.remove(rmd_path)
        FALSE
    })

    if (rendered) {
        cat(sprintf("   PDF: %s\n", pdf_path))
        return(pdf_path)
    }
    NULL
}
