test_that("tx_proportions sums to 1 per sample", {
  mat <- matrix(c(10, 0, 5, 20, 3, 7), nrow = 3)  # 2 tx x 3 samples
  p <- TranscriptRatio::tx_proportions(mat)
  expect_equal(colSums(p), rep(1, ncol(mat)), tolerance = 1e-8)
  expect_true(all(p > 0))
})

test_that("clr_transform removes gene-level total", {
  # Same composition (50:50) in samples 1 and 2 => identical CLR
  mat <- rbind(A = c(10, 5, 3), B = c(10, 5, 7))
  p <- TranscriptRatio::tx_proportions(mat)
  clr <- TranscriptRatio::clr_transform(p)
  expect_equal(unname(clr[, 1]), unname(clr[, 2]), tolerance = 1e-8)
  # CLR columns sum to ~0
  expect_equal(colSums(clr), rep(0, ncol(clr)), tolerance = 1e-8)
})

test_that("ratio_diff_test detects proportion switching", {
  set.seed(42)
  n <- 30
  # transcript A: 80% in control, 20% in case; B compensates
  base <- c(A = 8, B = 2)
  case_mat <- matrix(0, nrow = 2, ncol = n,
                     dimnames = list(c("TX_A", "TX_B"), NULL))
  ctrl_mat <- matrix(0, nrow = 2, ncol = n,
                     dimnames = list(c("TX_A", "TX_B"), NULL))
  for (i in seq_len(n)) {
    ctrl_mat[, i] <- base * runif(2, 0.8, 1.2) * 10
    case_mat[, i] <- c(A = 2, B = 8) * runif(2, 0.8, 1.2) * 10
  }
  mat <- cbind(ctrl_mat, case_mat)
  groups <- factor(c(rep("ctrl", n), rep("case", n)),
                   levels = c("ctrl", "case"))
  res <- TranscriptRatio::ratio_diff_test(mat, groups)
  expect_s3_class(res, "data.table")
  expect_equal(nrow(res), 2)
  a <- res[res$transcript == "TX_A", ]
  expect_lt(a$logFC, -1)          # A strongly down in case
  expect_lt(a$adj.P.Val, 0.05)
  b <- res[res$transcript == "TX_B", ]
  expect_gt(b$logFC, 1)           # B strongly up
  # proportions within each group should sum to ~1 per sample
  expect_true(all(abs(res$mean_prop_ctrl - res$mean_prop_case) > 0.3))
})

test_that("ratio_diff_test rejects >2 groups", {
  mat <- matrix(1:6 / 10, nrow = 2)
  expect_error(TranscriptRatio::ratio_diff_test(mat, c("a", "b", "c")))
})

test_that("cluster_tx returns polarisation structure", {
  set.seed(1)
  n <- 50
  # A and C co-vary positively; B mirrors them
  x <- rnorm(n)
  mat <- rbind(
    A = 5 + 2 * x + rnorm(n, 0, 0.3),
    B = 5 - 2 * x + rnorm(n, 0, 0.3),
    C = 5 + 2 * x + rnorm(n, 0, 0.3)
  )
  cl <- TranscriptRatio::cluster_tx(mat, k = 2)
  expect_equal(length(cl$cluster), 3)
  expect_gt(cl$separation, 0)
  # A and C should be in the same cluster, B in the other
  expect_equal(unname(cl$cluster["A"]), unname(cl$cluster["C"]))
  expect_false(identical(unname(cl$cluster["A"]), unname(cl$cluster["B"])))
})

test_that("survival_increment runs nested Cox models", {
  set.seed(7)
  n <- 200
  expr <- rnorm(n)
  ratio <- rnorm(n)
  # ratio has an extra effect beyond expr
  time <- rexp(n, 0.05 * exp(0.5 * expr + 0.8 * ratio))
  status <- rbinom(n, 1, 0.7)
  r <- TranscriptRatio::survival_increment(expr, ratio, time, status)
  expect_lt(r$lrt_p, 0.05)
  expect_gt(r$n, 0)
  expect_equal(length(r$cindex_base), 1)
})

test_that("extract_gene_block reads the right rows", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c(
    "sample\tS1\tS2\tS3",
    "ENST00000000001.1\t1\t2\t3",
    "ENST00000000002.2\t4\t5\t6",
    "ENST99999999999.1\t7\t8\t9"
  ), tf)
  m <- TranscriptRatio::extract_gene_block(
    tf, c("ENST00000000001", "ENST00000000002.5"))
  expect_equal(dim(m), c(2, 3))
  expect_equal(rownames(m), c("ENST00000000001.1", "ENST00000000002.2"))
  expect_equal(m["ENST00000000002.2", "S3"], 6)
  # column subsetting
  m2 <- TranscriptRatio::extract_gene_block(tf, "ENST00000000001.1",
                                            sample_ids = c("S2", "S3"))
  expect_equal(colnames(m2), c("S2", "S3"))
  unlink(tf)
})
