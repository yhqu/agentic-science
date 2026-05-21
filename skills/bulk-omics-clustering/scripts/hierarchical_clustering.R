# hierarchical_clustering.R
#
# Purpose:
#   Hierarchical (agglomerative) clustering with dendextend-friendly outputs.
#
# Inputs:
#   data            : numeric matrix, samples in rows
#   n_clusters      : integer
#   linkage_method  : "ward.D2" (default), "average", "complete", "single"
#   distance_metric : "euclidean" (default), "manhattan", "correlation"
#
# Outputs:
#   list(cluster_labels, clustering_object, linkage_method, distance_metric)
#   clustering_object is the hclust object suitable for dendextend.
#
# Example:
#   source("scripts/hierarchical_clustering.R")
#   res <- hierarchical_clustering(X, n_clusters = 3)

hierarchical_clustering <- function(data,
                                    n_clusters,
                                    linkage_method  = "ward.D2",
                                    distance_metric = "euclidean") {
  if (!is.matrix(data)) data <- as.matrix(data)
  if (!is.numeric(data)) stop("data must be numeric")

  if (linkage_method == "ward.D2" && distance_metric != "euclidean") {
    warning(sprintf("ward.D2 requires euclidean distance; coercing from '%s'",
                    distance_metric))
    distance_metric <- "euclidean"
  }

  d <- if (distance_metric == "correlation") {
    as.dist(1 - cor(t(data), use = "pairwise.complete.obs"))
  } else {
    dist(data, method = distance_metric)
  }

  hc <- hclust(d, method = linkage_method)
  cluster_labels <- cutree(hc, k = n_clusters)
  sizes <- as.integer(table(cluster_labels))
  cat(sprintf("[hierarchical] %d clusters (linkage=%s, metric=%s); sizes: %s\n",
              n_clusters, linkage_method, distance_metric,
              paste(sizes, collapse = ", ")))

  invisible(list(
    cluster_labels    = as.integer(cluster_labels) - 1L,   # 0-indexed
    clustering_object = hc,
    linkage_method    = linkage_method,
    distance_metric   = distance_metric
  ))
}
