library(testthat)

test_that("null_uniformity detects a well-calibrated null", {
  set.seed(1)
  p <- runif(10000)
  expect_lt(abs(null_uniformity(p) - 0.05), 0.01)
})

test_that("null_uniformity flags an inflated null", {
  # Beta(0.5,1) is skewed toward 0 -> frac(p<0.05) well above 0.05
  set.seed(2)
  p <- stats::rbeta(10000, 0.5, 1)
  expect_gt(null_uniformity(p), 0.06)
})

test_that("null_uniformity returns NA for empty input", {
  expect_true(is.na(null_uniformity(numeric(0))))
  expect_true(is.na(null_uniformity(c(NA_real_, NaN))))
})

test_that("split_half_null partitions samples without overlap", {
  seen <- list()
  f <- function(a, b) {
    seen[[length(seen) + 1L]] <<- list(a = a, b = b)
    rep(0.5, 3)
  }
  np <- split_half_null(1:10, nsplit = 3L, fun = f, seed = 42)
  expect_length(np, 9)
  expect_length(seen, 3L)
  for (pair in seen) {
    all_idx <- c(pair$a, pair$b)
    expect_length(all_idx, 10L)                 # full partition
    expect_length(unique(all_idx), 10L)         # no overlap, no loss
    expect_setequal(all_idx, 1:10)
  }
})

test_that("split_half_null rejects too-few samples and bad fun", {
  expect_error(split_half_null(1:3, fun = function(a, b) 0.5))
  expect_error(split_half_null(1:10, fun = "not a function"))
})

test_that("calibrate_null maps uniform null p to uniform calibrated p", {
  set.seed(3)
  null_p <- runif(5000)
  obs <- runif(200)
  cal <- calibrate_null(obs, null_p)
  expect_equal(nrow(cal), 200)
  expect_true(all(cal$fdr >= cal$p_cal - 1e-12))   # BH is monotone
  # small observed p must stay small after calibration
  expect_lt(cal$p_cal[which.min(obs)], 0.05)
})

test_that("calibrate_null repairs an inflated framework", {
  # Null from Beta(0.5,1): inflated. Observed p drawn from the same
  # inflated distribution under the null hypothesis must map to ~uniform.
  set.seed(4)
  null_p <- stats::rbeta(20000, 0.5, 1)
  obs <- stats::rbeta(5000, 0.5, 1)          # pure null features
  raw_frac <- mean(obs < 0.05)
  cal <- calibrate_null(obs, null_p)
  expect_gt(raw_frac, 0.10)                  # raw is badly inflated
  expect_lt(mean(cal$p_cal < 0.05), 0.07)    # calibrated is near nominal
})

test_that("calibrate_null rejects empty null", {
  expect_error(calibrate_null(runif(10), numeric(0)))
})

test_that("diagnose_and_repair returns the documented structure", {
  set.seed(5)
  f <- function(a, b) {
    # deterministic pseudo-test on 5 features
    stats::runif(5, min = 0, max = 1)
  }
  res <- diagnose_and_repair(1:12, fun = f, p_obs = runif(5),
                             nsplit = 2L, seed = 7)
  expect_named(res, c("null_p", "null_frac", "verdict", "calibrated",
                      "n_significant"))
  expect_true(res$verdict %in% c("calibrated", "inflated"))
  expect_equal(nrow(res$calibrated), 5)
})

test_that("diagnose_and_repair flags a known-inflated framework", {
  # fun returns Beta(0.5,1) p-values under the pseudo-contrast -> inflated
  set.seed(8)
  f <- function(a, b) stats::rbeta(200, 0.5, 1)
  res <- diagnose_and_repair(1:20, fun = f, p_obs = stats::rbeta(200, 0.5, 1),
                             nsplit = 2L, seed = 11)
  expect_equal(res$verdict, "inflated")
  expect_gt(res$null_frac, 0.06)
})