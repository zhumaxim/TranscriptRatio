# Plan-C work item B: empirical FDR control of the CLR + split-half
# calibration pipeline under known ground truth.
#
# Design (per memo section 4):
#  - Simulate G genes, 2-6 isoforms each, 50 samples (25 vs 25).
#  - Dirichlet base proportions + lognormal biological noise +
#    multinomial counts (library-size variation).
#  - 10% of genes carry a true single-isoform proportion shift
#    (|log2FC| in {0.6, 1.0, 1.5}); the rest are null.
#  - Per replicate: observed tumor-vs-normal contrast via ratio_diff_test;
#    split-half null (within-group splits, 3 splits); calibrate; compute
#    empirical FDR (fraction of FDR<0.05 discoveries that are null) and
#    power; raw BH as control arm.
#  - Mis-specification arm: inject extra variance into high-shift genes'
#    CLR values so the null inflates, verifying the repair mechanism
#    works on the CLR pipeline too.
#  - 10 seeds aggregated.
suppressPackageStartupMessages({
  library(limma); library(data.table); library(matrixStats)
})
source("D:/maxim/TranscriptRatio/R/ratios.R")
source("D:/maxim/TranscriptRatio/R/calibrate_null.R")

OUT <- "D:/maxim/work/20261222/se_build"

set_class <- function(x) { x <- as.matrix(x); x }

sim_dataset <- function(seed, G = 2000, n = 50L,
                        shift_frac = 0.10, lib_mean = 2e7) {
  set.seed(seed)
  n_iso <- sample(2:6, G, replace = TRUE)
  tx_id <- unlist(lapply(seq_len(G), function(g)
    paste0("G", sprintf("%05d", g), ".T", seq_len(n_iso[g]))))
  gene_of_tx <- rep(paste0("G", sprintf("%05d", seq_len(G))), n_iso)
  # base proportions per gene (Dirichlet-ish via random normalised)
  base <- matrix(runif(sum(n_iso)), nrow = sum(n_iso))
  base <- base / matrix(rowSums(base), nrow = nrow(base),
                        ncol = 1)  # placeholder; fix below
  # proper: per-gene Dirichlet via gamma
  props <- matrix(0, nrow = length(tx_id), ncol = n)
  k <- 0
  for (g in seq_len(G)) {
    m <- n_iso[g]
    a <- rgamma(m, shape = 2, rate = 1)
    pr <- a / sum(a)
    props[(k + 1):(k + m), ] <- matrix(pr, m, n, ncol = n)
    k <- k + m
  }
  # biological noise: lognormal per gene-isoform-sample
  bio <- matrix(rlnorm(length(props), 0, 0.4), nrow = nrow(props))
  props <- props * bio
  props <- props / matrix(rowSums(props), nrow = nrow(props), ncol = ncol(props))

  grp <- factor(rep(c("case", "ctrl"), each = n / 2),
                levels = c("ctrl", "case"))

  # true shifts: pick shift_frac of genes, shift ONE isoform up by 2^lfc
  shift_genes <- sample(seq_len(G), round(G * shift_frac))
  lfc_vals <- c(0.6, 1.0, 1.5)
  is_true <- rep(FALSE, length(tx_id))
  true_lfc <- rep(0, length(tx_id))
  k <- 0
  for (g in seq_len(G)) {
    m <- n_iso[g]
    if (g %in% shift_genes) {
      ti <- sample.int(m, 1)
      lfc <- sample(lfc_vals, 1)
      # apply to case samples only: multiply proportion, renormalise
      case_cols <- which(grp == "case")
      props[(k + ti), case_cols] <- props[(k + ti), case_cols] * 2^lfc
      for (j in case_cols) {
        col <- props[(k + 1):(k + m), j]
        props[(k + 1):(k + m), j] <- col / sum(col)
      }
      is_true[(k + 1):(k + m)][ti] <- TRUE
      true_lfc[(k + 1):(k + m)][ti] <- lfc
    }
    k <- k + m
  }

  # multinomial counts with library-size variation
  lib <- rlnorm(n, log(lib_mean), 0.3)
  cnt <- matrix(0L, nrow = length(tx_id), ncol = n,
                dimnames = list(tx_id, NULL))
  for (j in seq_len(n)) {
    cnt[, j] <- rmultinom(1, size = round(lib[j]), prob = props[, j])
  }
  # TPM-like scale for ratio_diff_test (it expects intensity, proportions)
  tpm <- sweep(cnt, 2, colSums(cnt), "/") * 1e6

  list(tpm = tpm, gene_of_tx = gene_of_tx, grp = grp,
       is_true = is_true, true_lfc = true_lfc, n_iso = n_iso)
}

# wrapper for split_half_null: fun(idx_a, idx_b) on the same matrix
make_runner <- function(mat, gene_of_tx) {
  function(ia, ib) {
    groups <- factor(rep(c("A", "B"), c(length(ia), length(ib))),
                     levels = c("A", "B"))
    res <- ratio_diff_test(mat[, c(ia, ib), drop = FALSE], groups,
                           gene_of_tx = gene_of_tx, trend = FALSE)
    res$P.Value
  }
}

run_replicate <- function(seed, mis_spec = FALSE) {
  d <- sim_dataset(seed)
  mat <- d$tpm; gene_of_tx <- d$gene_of_tx
  runner <- make_runner(mat, gene_of_tx)

  # observed contrast
  groups_obs <- factor(as.character(d$grp), levels = c("ctrl", "case"))
  res_obs <- ratio_diff_test(mat, groups_obs, gene_of_tx = gene_of_tx,
                             trend = FALSE)
  p_obs <- res_obs$P.Value
  # ratio_diff_test may filter low-expression transcripts; align truth
  # via the returned transcript column (no positional assumption).
  is_true <- d$is_true[match(res_obs$transcript, rownames(mat))]
  stopifnot(!any(is.na(res_obs$transcript)))

  # split-half null within each group
  case_idx <- which(d$grp == "case"); ctrl_idx <- which(d$grp == "ctrl")
  p_null_case <- split_half_null(case_idx, nsplit = 3L, fun = runner,
                                 seed = seed * 1000L + 1L)
  p_null_ctrl <- split_half_null(ctrl_idx, nsplit = 3L, fun = runner,
                                 seed = seed * 1000L + 2L)
  p_null <- c(p_null_case, p_null_ctrl)

  null_frac <- null_uniformity(p_null)

  # raw BH and calibrated
  fdr_raw <- p.adjust(p_obs, "BH")
  cal <- calibrate_null(p_obs, p_null)

  emp_fdr <- function(fdr_vec) {
    sig <- !is.na(fdr_vec) & fdr_vec < 0.05
    if (sum(sig) == 0) return(list(fdr = 0, power = 0, n_sig = 0))
    fp <- sum(!is_true[sig])
    list(fdr = fp / sum(sig),
         power = sum(is_true[sig]) / sum(is_true),
         n_sig = sum(sig))
  }
  r_raw <- emp_fdr(fdr_raw)
  r_cal <- emp_fdr(cal$fdr)

  list(seed = seed, mis_spec = mis_spec,
       null_frac = null_frac,
       raw_fdr = r_raw$fdr, raw_power = r_raw$power, raw_nsig = r_raw$n_sig,
       cal_fdr = r_cal$fdr, cal_power = r_cal$power, cal_nsig = r_cal$n_sig,
       n_true = sum(is_true), n_tested = length(p_obs))
}

cat("[1] clean arm: 10 seeds...\n")
res_clean <- lapply(1:10, function(s) run_replicate(s, mis_spec = FALSE))

cat("[2] mis-specification arm (variance inflation on shifted genes)...\n")
# For mis-spec arm we reuse sim but inject extra CLR variance: simplest
# faithful route is to add heteroscedastic noise to case samples for
# shifted genes before testing. Implemented inline here.
run_replicate_ms <- function(seed) {
  d <- sim_dataset(seed)
  mat <- d$tpm; gene_of_tx <- d$gene_of_tx
  # inject: for true-shift transcripts in case samples, multiply TPM by
  # lognormal(0, 1.2) -> excess variance not modelled by the test
  case_cols <- which(d$grp == "case")
  ti <- which(d$is_true)
  noise <- matrix(rlnorm(length(ti) * length(case_cols), 0, 1.2),
                  nrow = length(ti))
  mat[ti, case_cols] <- mat[ti, case_cols] * noise
  runner <- make_runner(mat, gene_of_tx)

  groups_obs <- factor(as.character(d$grp), levels = c("ctrl", "case"))
  res_obs <- ratio_diff_test(mat, groups_obs, gene_of_tx = gene_of_tx,
                             trend = FALSE)
  p_obs <- res_obs$P.Value
  is_true <- d$is_true[match(res_obs$transcript, rownames(mat))]

  case_idx <- which(d$grp == "case"); ctrl_idx <- which(d$grp == "ctrl")
  p_null <- c(
    split_half_null(case_idx, nsplit = 3L, fun = runner, seed = seed * 1000L + 1L),
    split_half_null(ctrl_idx, nsplit = 3L, fun = runner, seed = seed * 1000L + 2L))
  null_frac <- null_uniformity(p_null)

  fdr_raw <- p.adjust(p_obs, "BH")
  cal <- calibrate_null(p_obs, p_null)
  emp_fdr <- function(fdr_vec) {
    sig <- !is.na(fdr_vec) & fdr_vec < 0.05
    if (sum(sig) == 0) return(list(fdr = 0, power = 0, n_sig = 0))
    list(fdr = sum(!is_true[sig]) / sum(sig),
         power = sum(is_true[sig]) / sum(is_true), n_sig = sum(sig))
  }
  r_raw <- emp_fdr(fdr_raw); r_cal <- emp_fdr(cal$fdr)
  list(seed = seed, mis_spec = TRUE, null_frac = null_frac,
       raw_fdr = r_raw$fdr, raw_power = r_raw$power, raw_nsig = r_raw$n_sig,
       cal_fdr = r_cal$fdr, cal_power = r_cal$power, cal_nsig = r_cal$n_sig,
       n_true = sum(is_true), n_tested = length(p_obs))
}
res_ms <- lapply(1:10, function(s) run_replicate_ms(s))

all_res <- rbindlist(c(res_clean, res_ms))
fwrite(all_res, file.path(OUT, "planB_sim_fdr.tsv"), sep = "\t")

cat("\n=== summary ===\n")
for (arm in c(FALSE, TRUE)) {
  sub <- all_res[mis_spec == arm]
  cat(sprintf("\narm mis_spec=%s (n seeds=%d):\n", arm, nrow(sub)))
  cat("  null_frac: median", round(median(sub$null_frac), 4),
      " range", round(min(sub$null_frac), 4), "-", round(max(sub$null_frac), 4), "\n")
  cat("  raw  BH: FDR median", round(median(sub$raw_fdr), 4),
      " power median", round(median(sub$raw_power), 4), "\n")
  cat("  calibrated: FDR median", round(median(sub$cal_fdr), 4),
      " power median", round(median(sub$cal_power), 4), "\n")
}
cat("\n[done]\n")