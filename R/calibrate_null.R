#' Empirical-null calibration and null-uniformity diagnosis for DTU p-values
#'
#' Method-agnostic post-hoc layer: diagnose whether a DTU/DTE framework's
#' null p-values are uniform, and repair its FDR by re-mapping observed
#' p-values through the framework's empirical null CDF. The null is built
#' from random within-group split-half pseudo-contrasts, which contain no
#' true group contrast by construction.
#'
#' @name calibrate_null
NULL

#' Diagnose null uniformity of a vector of p-values.
#'
#' Under a correctly specified model, null p-values are uniform on [0, 1],
#' so `frac(p < alpha)` should be approximately `alpha`. A systematic
#' excess indicates null inflation (anti-calibration) and therefore that
#' the framework's regular BH-FDR is unreliable.
#'
#' @param p Numeric vector of p-values from a null (no-contrast) analysis.
#' @param alpha Numeric, nominal threshold (default 0.05).
#' @return Numeric: fraction of p-values below `alpha`.
#' @export
null_uniformity <- function(p, alpha = 0.05) {
  p <- p[is.finite(p) & !is.na(p)]
  if (length(p) == 0L) return(NA_real_)
  mean(p < alpha)
}

#' Build a split-half empirical null from within-group pseudo-contrasts.
#'
#' Randomly splits the samples of one group into two pseudo-groups
#' `nsplit` times and returns the p-values of a supplied test function
#' applied to each pseudo-contrast. The pooled p-values form an empirical
#' null that reflects the framework's own test statistic and variance
#' structure, with no true group contrast present.
#'
#' @param samples Integer or logical vector, indices of the samples belonging
#'   to the group to split (e.g. the tumour samples).
#' @param nsplit Integer, number of random splits (default 5).
#' @param fun Function. Called as `fun(idx_a, idx_b)`; must return a numeric
#'   vector of p-values, one per tested feature, named by feature.
#' @param seed Integer, random seed for reproducibility (default 20261223).
#' @return Numeric vector of pooled null p-values.
#' @export
split_half_null <- function(samples, nsplit = 5L, fun, seed = 20261223L) {
  if (!is.function(fun)) stop("`fun` must be a function(idx_a, idx_b)")
  samples <- as.integer(samples)
  n <- length(samples)
  if (n < 4L) stop("need at least 4 samples to split")
  set.seed(as.integer(seed))
  out <- vector("list", nsplit)
  for (k in seq_len(nsplit)) {
    perm <- samples[sample.int(n)]
    half <- ceiling(n / 2L)
    out[[k]] <- fun(perm[seq_len(half)], perm[-seq_len(half)])
  }
  p <- unlist(out, use.names = FALSE)
  p[is.finite(p)]
}

#' Calibrate observed p-values against an empirical null.
#'
#' Re-maps each observed p-value through the null empirical CDF,
#' `p_cal = F_null(p_obs)`, then applies BH adjustment. This restores
#' nominal null behaviour for a mis-calibrated framework without touching
#' its test statistic. Features whose null p-value is missing are returned
#' as `NA`.
#'
#' @param p_obs Numeric vector, observed p-values (one per feature).
#' @param p_null Numeric vector, empirical null p-values from
#'   \code{\link{split_half_null}}.
#' @return Data frame with columns `p_cal` (calibrated p-value) and
#'   `fdr` (BH-adjusted calibrated p-value).
#' @export
calibrate_null <- function(p_obs, p_null) {
  p_null <- p_null[is.finite(p_null)]
  if (length(p_null) == 0L) stop("`p_null` is empty")
  F_null <- stats::ecdf(p_null)
  p_cal <- F_null(p_obs)
  fdr <- stats::p.adjust(p_cal, method = "BH")
  data.frame(p_cal = as.numeric(p_cal), fdr = as.numeric(fdr))
}

#' Full diagnose-and-repair workflow for one framework.
#'
#' Convenience wrapper: builds a split-half null, reports the
#' null-uniformity diagnostic and the verdict, and returns calibrated FDRs.
#' This is the single entry point recommended in the manuscript's decision
#' guide.
#'
#' @param samples Integer/logical vector, indices of the group to split.
#' @param fun Function `fun(idx_a, idx_b)` returning named p-values.
#' @param p_obs Numeric vector, observed p-values from the real contrast,
#'   in the same feature order as `fun` returns.
#' @param nsplit Integer, number of random splits (default 5).
#' @param alpha Numeric, nominal null-uniformity threshold (default 0.05).
#' @param inflation_tol Numeric, relative tolerance on `alpha` beyond which
#'   the framework is flagged as inflated (default 0.20, i.e. frac > 0.06).
#' @param seed Integer, random seed (default 20261223).
#' @return List with `null_p`, `null_frac`, `verdict` ("calibrated" or
#'   "inflated"), `calibrated` (data frame of `p_cal`/`fdr`), and
#'   `n_significant` (calibrated FDR < 0.05).
#' @export
diagnose_and_repair <- function(samples, fun, p_obs, nsplit = 5L,
                                alpha = 0.05, inflation_tol = 0.20,
                                seed = 20261223L) {
  null_p <- split_half_null(samples, nsplit = nsplit, fun = fun, seed = seed)
  frac <- null_uniformity(null_p, alpha = alpha)
  verdict <- if (is.finite(frac) && frac > alpha * (1 + inflation_tol)) {
    "inflated"
  } else {
    "calibrated"
  }
  cal <- calibrate_null(p_obs, null_p)
  list(
    null_p = null_p,
    null_frac = frac,
    verdict = verdict,
    calibrated = cal,
    n_significant = sum(!is.na(cal$fdr) & cal$fdr < 0.05)
  )
}