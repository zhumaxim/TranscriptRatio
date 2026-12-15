#' Transcript correlation-structure clustering
#'
#' Formalises the "two-cluster" structure observed across samples: within a
#' gene, some transcripts rise together while others fall in mirror image.
#'
#' @name cluster_tx
NULL

#' Cluster transcripts of a gene by sample-wise CLR correlation structure.
#'
#' Computes the transcript x transcript Pearson correlation of CLR profiles
#' across samples, then hierarchically clusters them. Optionally reports
#' within/between-cluster mean correlations (the "polarisation" statistic).
#'
#' @param mat Numeric matrix, transcripts x samples (one gene's block,
#'   raw TPM scale).
#' @param k Integer, number of clusters (default 2).
#' @param pseudo Numeric, pseudocount (default 0.01).
#' @param method Character, correlation method passed to \code{stats::cor}
#'   ("pearson" or "spearman"; default "pearson").
#' @return List with: corr (transcript x transcript correlation matrix),
#'   cluster (integer vector per transcript), within_mean, between_mean
#'   (mean within/between cluster correlations), and silhouette-like
#'   separation score (between - within).
#' @export
cluster_tx <- function(mat, k = 2L, pseudo = 0.01, method = "pearson") {
  props <- tx_proportions(mat, pseudo = pseudo)
  clr <- clr_transform(props)
  # transcript x transcript correlation = correlate ROWS (transcripts)
  cm <- stats::cor(t(clr), method = method)

  d <- stats::as.dist(1 - cm)
  hc <- stats::hclust(d, method = "average")
  cl <- stats::cutree(hc, k = k)

  same <- outer(cl, cl, "==")
  diag(same) <- FALSE
  within_mean <- mean(cm[same])
  between_mean <- mean(cm[!same & upper.tri(cm)])

  list(
    corr = cm,
    cluster = cl,
    hclust = hc,
    within_mean = within_mean,
    between_mean = between_mean,
    # separation > 0 means strong polarisation:
    # within-cluster positively correlated, between-cluster negatively
    separation = within_mean - between_mean
  )
}
