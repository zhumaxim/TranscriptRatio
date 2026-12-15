#' Incremental prognostic analysis: do transcript ratios add value beyond
#' gene-level expression?
#'
#' @name survival
NULL

#' Multivariable Cox test of incremental prognostic value.
#'
#' Fits two nested Cox models on the same samples:
#' \describe{
#'   \item{base}{gene-level expression (continuous, z-scored)}
#'   \item{full}{base + transcript ratio feature(s)}
#' }
#' and compares them by likelihood-ratio test, C-index change and AIC.
#'
#' @param expr Numeric vector, gene-level expression (e.g. log2(TPM+1)).
#' @param ratio Numeric vector or matrix, transcript proportion feature(s)
#'   (e.g. proportion of the tumour-suppressive transcript). If a matrix,
#'   columns are entered as separate covariates.
#' @param time Numeric vector, survival time.
#' @param status Integer/logical vector, event indicator.
#' @return List with: lrt_p (likelihood-ratio p-value), delta_aic,
#'   cindex_base, cindex_full, delta_cindex, fit_base, fit_full.
#' @export
survival_increment <- function(expr, ratio, time, status) {
  scale_safe <- function(m) apply(m, 2, function(v) {
    s <- stats::sd(v); if (s == 0) v - mean(v) else (v - mean(v)) / s
  })
  stopifnot(length(expr) == length(time), length(expr) == length(status),
            length(ratio) >= length(expr))
  ok <- stats::complete.cases(expr, time, status)
  if (is.matrix(ratio)) ok <- ok & stats::complete.cases(ratio)
  z <- function(x) { m <- mean(x); s <- stats::sd(x); if (s == 0) x - m else (x - m) / s }
  expr <- z(expr)[ok]
  time <- time[ok]; status <- as.integer(status)[ok]
  R <- if (is.matrix(ratio)) scale_safe(ratio)[ok, , drop = FALSE] else
        z(ratio)[ok]

  d_base <- data.frame(time = time, status = status, expr = expr)
  R_df <- as.data.frame(R)
  names(R_df) <- paste0("ratio", seq_len(ncol(R_df)))
  d_full <- cbind(d_base, R_df)

  fit_base <- survival::coxph(survival::Surv(time, status) ~ expr,
                              data = d_base, ties = "efron", x = TRUE,
                              model = TRUE)
  rhs <- paste(c("expr", names(R_df)), collapse = " + ")
  fit_full <- survival::coxph(
    stats::as.formula(paste("survival::Surv(time, status) ~", rhs)),
    data = d_full, ties = "efron", x = TRUE, model = TRUE
  )

  an <- stats::anova(fit_base, fit_full)
  # column name varies by R/survival version: "Pr(>|Chi|)" or "Pr(>Chi)"
  pcol <- grep("Pr\\(", colnames(an), value = TRUE)[1]
  anova_p <- an[[pcol]][2]
  ci_base <- survival::concordance(fit_base)$concordance[1]
  ci_full <- survival::concordance(fit_full)$concordance[1]

  # coxph objects lack $aic; compute manually: AIC = -2*logLik + 2*k
  aic_base <- -2 * fit_base$loglik[2] + 2 * length(fit_base$coefficients)
  aic_full <- -2 * fit_full$loglik[2] + 2 * length(fit_full$coefficients)

  list(
    lrt_p = anova_p,
    delta_aic = aic_base - aic_full,
    cindex_base = ci_base,
    cindex_full = ci_full,
    delta_cindex = ci_full - ci_base,
    n = sum(ok),
    fit_base = fit_base,
    fit_full = fit_full
  )
}

#' Convenience: run incremental survival across several cohorts.
#'
#' @param cohort_list Named list; each element a list(expr=, ratio=, time=,
#'   status=) for one cohort.
#' @return data.table summarising one row per cohort.
#' @export
survival_increment_pancancer <- function(cohort_list) {
  out <- lapply(names(cohort_list), function(nm) {
    r <- do.call(survival_increment, cohort_list[[nm]])
    data.table::data.table(
      cohort = nm, n = r$n, lrt_p = r$lrt_p, delta_aic = r$delta_aic,
      cindex_base = r$cindex_base, cindex_full = r$cindex_full,
      delta_cindex = r$delta_cindex
    )
  })
  data.table::rbindlist(out)
}
