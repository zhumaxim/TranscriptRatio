# Plan-C work item C: sample-size gradient + cross-fitting robustness
# of the split-half empirical-null calibration on the CLR pipeline.
#
# Arms:
#  - shared    : null built from split-half of the SAME samples used in
#                the observed contrast (current practice, P2.7 style).
#  - crossfit  : K=2 folds; observed contrast on 75% of samples, null
#                built from the disjoint 25% holdout. Removes any
#                sample-reuse dependence between p_obs and p_null.
# Gradient: n per group in {10, 15, 25, 50}; 5 seeds per cell.
# Metrics per cell: null_frac (median), mate-aware empirical FDR of
# raw BH and calibrated (truth three-way: primary / mate / other),
# power on primary truths.
suppressPackageStartupMessages({
  library(limma); library(data.table)
})
source("D:/maxim/TranscriptRatio/R/ratios.R")
source("D:/maxim/TranscriptRatio/R/calibrate_null.R")

OUT <- "D:/maxim/work/20261222/se_build"

sim_dataset <- function(seed, G = 2000, n = 50L, shift_frac = 0.10,
                        lib_mean = 2e7) {
  set.seed(seed)
  n_iso <- sample(2:6, G, replace = TRUE)
  tx_id <- unlist(lapply(seq_len(G), function(g)
    paste0("G", sprintf("%05d", g), ".T", seq_len(n_iso[g]))))
  gene_of_tx <- rep(paste0("G", sprintf("%05d", seq_len(G))), n_iso)
  gidx <- rep(seq_len(G), n_iso)
  props <- matrix(0, nrow = length(tx_id), ncol = n)
  k <- 0
  for (g in seq_len(G)) {
    m <- n_iso[g]
    a <- rgamma(m, shape = 2, rate = 1)
    pr <- a / sum(a)
    props[(k + 1):(k + m), ] <- matrix(pr, m, n, ncol = n)
    k <- k + m
  }
  bio <- matrix(rlnorm(length(props), 0, 0.4), nrow = nrow(props))
  props <- props * bio
  props <- props / matrix(rowSums(props), nrow = nrow(props),
                          ncol = ncol(props))
  n_case <- floor(n / 2); n_ctrl <- n - n_case
  grp <- factor(c(rep("case", n_case), rep("ctrl", n_ctrl)),
                levels = c("ctrl", "case"))
  shift_genes <- sample(seq_len(G), round(G * shift_frac))
  lfc_vals <- c(0.6, 1.0, 1.5)
  is_true <- rep(FALSE, length(tx_id))
  k <- 0
  for (g in seq_len(G)) {
    m <- n_iso[g]
    if (g %in% shift_genes) {
      ti <- sample.int(m, 1)
      lfc <- sample(lfc_vals, 1)
      case_cols <- which(grp == "case")
      props[(k + ti), case_cols] <- props[(k + ti), case_cols] * 2^lfc
      for (j in case_cols) {
        col <- props[(k + 1):(k + m), j]
        props[(k + 1):(k + m), j] <- col / sum(col)
      }
      is_true[(k + 1):(k + m)][ti] <- TRUE
    }
    k <- k + m
  }
  lib <- rlnorm(n, log(lib_mean), 0.3)
  cnt <- matrix(0L, nrow = length(tx_id), ncol = n,
                dimnames = list(tx_id, NULL))
  for (j in seq_len(n)) {
    cnt[, j] <- rmultinom(1, size = round(lib[j]), prob = props[, j])
  }
  tpm <- sweep(cnt, 2, colSums(cnt), "/") * 1e6
  list(tpm = tpm, gene_of_tx = gene_of_tx, grp = grp, is_true = is_true,
       shift_genes = shift_genes, gidx = gidx)
}

make_runner <- function(mat, gene_of_tx) {
  function(ia, ib) {
    groups <- factor(rep(c("A", "B"), c(length(ia), length(ib))),
                     levels = c("A", "B"))
    res <- ratio_diff_test(mat[, c(ia, ib), drop = FALSE], groups,
                           gene_of_tx = gene_of_tx, trend = FALSE)
    res$P.Value
  }
}

# shared arm: observed on all samples, null = split-half same samples
run_shared <- function(seed, n) {
  d <- sim_dataset(seed, n = n)
  mat <- d$tpm
  runner <- make_runner(mat, d$gene_of_tx)
  groups_obs <- factor(as.character(d$grp), levels = c("ctrl", "case"))
  res_obs <- ratio_diff_test(mat, groups_obs, gene_of_tx = d$gene_of_tx,
                             trend = FALSE)
  p_obs <- res_obs$P.Value
  tx <- res_obs$transcript
  g <- d$gidx[match(tx, rownames(mat))]
  is_true <- d$is_true[match(tx, rownames(mat))]
  is_shift_gene <- g %in% d$shift_genes

  case_idx <- which(d$grp == "case"); ctrl_idx <- which(d$grp == "ctrl")
  p_null <- c(
    split_half_null(case_idx, nsplit = 3L, fun = runner,
                    seed = seed * 1000L + 1L),
    split_half_null(ctrl_idx, nsplit = 3L, fun = runner,
                    seed = seed * 1000L + 2L))
  nf <- null_uniformity(p_null)
  cal <- calibrate_null(p_obs, p_null)
  fdr_raw <- p.adjust(p_obs, "BH")
  list(nf = nf, fdr_raw = fdr_raw, fdr_cal = cal$fdr,
       is_true = is_true, is_shift_gene = is_shift_gene)
}

# crossfit arm: K=2 folds; observed contrast on 75% of samples,
# null from the disjoint 25% holdout (two-sided split-half within it).
run_crossfit <- function(seed, n, K = 2L) {
  d <- sim_dataset(seed, n = n)
  mat <- d$tpm
  runner <- make_runner(mat, d$gene_of_tx)
  grp <- as.character(d$grp)
  case_all <- which(grp == "case"); ctrl_all <- which(grp == "ctrl")
  set.seed(seed * 7919L)
  case_hold <- sample(case_all, floor(length(case_all) / K))
  ctrl_hold <- sample(ctrl_all, floor(length(ctrl_all) / K))

  p_obs <- c(); p_null <- c()
  tx_parts <- list()
  for (k in seq_len(K)) {
    hold_c <- case_hold; hold_x <- ctrl_hold
    obs_c <- setdiff(case_all, hold_c); obs_x <- setdiff(ctrl_all, hold_x)
    g_obs <- factor(c(rep("ctrl", length(obs_x)), rep("case", length(obs_c))),
                    levels = c("ctrl", "case"))
    res_k <- ratio_diff_test(mat[, c(obs_x, obs_c)], g_obs,
                             gene_of_tx = d$gene_of_tx, trend = FALSE)
    p_obs <- c(p_obs, res_k$P.Value)
    tx_parts[[k]] <- res_k$transcript
    # null from holdout samples only (disjoint from observed)
    p_null <- c(p_null,
      split_half_null(hold_c, nsplit = 2L, fun = runner,
                      seed = seed * 1000L + 10L + k),
      split_half_null(hold_x, nsplit = 2L, fun = runner,
                      seed = seed * 1000L + 20L + k))
  }
  nf <- null_uniformity(p_null)
  cal <- calibrate_null(p_obs, p_null)
  fdr_raw <- p.adjust(p_obs, "BH")
  # align truth labels to the CONCATENATED p_obs (folds may test
  # different transcript subsets; label per fold, then concat)
  tx_all <- unlist(tx_parts)
  g <- d$gidx[match(tx_all, rownames(mat))]
  list(nf = nf, fdr_raw = fdr_raw, fdr_cal = cal$fdr,
       is_true = d$is_true[match(tx_all, rownames(mat))],
       is_shift_gene = g %in% d$shift_genes)
}

summarise <- function(res_list, arm, n) {
  nfs <- sapply(res_list, function(r) r$nf)
  fdr_raw <- sapply(res_list, function(r) {
    sig <- !is.na(r$fdr_raw) & r$fdr_raw < 0.05
    if (sum(sig) == 0) return(0)
    sum(!r$is_shift_gene[sig]) / sum(sig)   # mate-aware: other-class only
  })
  fdr_cal <- sapply(res_list, function(r) {
    sig <- !is.na(r$fdr_cal) & r$fdr_cal < 0.05
    if (sum(sig) == 0) return(0)
    sum(!r$is_shift_gene[sig]) / sum(sig)
  })
  power <- sapply(res_list, function(r) {
    sig <- !is.na(r$fdr_cal) & r$fdr_cal < 0.05
    sum(r$is_true[sig]) / sum(r$is_true)
  })
  data.table(arm = arm, n_per_group = n, seeds = length(res_list),
             null_frac_med = median(nfs),
             null_frac_max = max(nfs),
             fdr_raw_med = median(fdr_raw), fdr_cal_med = median(fdr_cal),
             fdr_cal_max = max(fdr_cal), power_cal_med = median(power))
}

# run the full gradient only when invoked with no trailing args (the
# debug script passes an argument to source functions without running it)
if (length(commandArgs(trailingOnly = TRUE)) == 0) {
sizes <- c(10L, 15L, 25L, 50L)
rows <- list()
cat("[1] shared arm gradient...\n")
for (n in sizes) {
  res <- lapply(1:5, function(s) run_shared(s, n))
  rows[[length(rows) + 1]] <- summarise(res, "shared", n)
  cat("   n =", n, "done\n")
}
# crossfit feasibility: holdout per group = floor(n/4); split_half_null
# needs >= 4 samples per side, so crossfit is only feasible for n >= 16.
cat("[2] crossfit arm (K=2, feasible sizes only)...\n")
for (n in sizes[sizes >= 16L]) {
  res <- lapply(1:5, function(s) run_crossfit(s, n))
  rows[[length(rows) + 1]] <- summarise(res, "crossfit", n)
  cat("   n =", n, "done\n")
}
for (n in sizes[sizes < 16L]) {
  cat(sprintf("   n = %d: crossfit infeasible (holdout < 4 samples/group)\n", n))
}

tab <- rbindlist(rows)
fwrite(tab, file.path(OUT, "planC_sim_nxfit.tsv"), sep = "\t")
cat("\n=== summary ===\n")
print(tab)
cat("\n[done]\n")
}