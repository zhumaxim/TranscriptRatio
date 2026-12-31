# Plan-C work item B diagnostic: decompose the empirical FDR of the
# clean arm into three ground-truth categories:
#   primary = the shifted isoform (true target)
#   mate    = other isoforms of a shifted gene (proportions genuinely
#             change after within-gene renormalisation, but were labelled
#             null in the original is_true vector)
#   other   = transcripts of genes with no shift (truly null)
# If "other" FP count is small, the naive FDR ~0.27 is a labelling
# artefact, not a failure of FDR control.
suppressPackageStartupMessages({
  library(limma); library(data.table)
})
source("D:/maxim/TranscriptRatio/R/ratios.R")
source("D:/maxim/TranscriptRatio/R/calibrate_null.R")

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
  grp <- factor(rep(c("case", "ctrl"), each = n / 2),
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

breakdown <- function(fdr_vec, is_true, is_shift_gene, label) {
  sig <- !is.na(fdr_vec) & fdr_vec < 0.05
  n_sig <- sum(sig)
  if (n_sig == 0) { cat("  ", label, ": 0 sig\n", sep = ""); return() }
  n_prim <- sum(is_true[sig])
  n_mate <- sum(is_shift_gene[sig] & !is_true[sig])
  n_other <- sum(!is_shift_gene[sig])
  cat(sprintf("  %s: n_sig=%d | primary=%d mate=%d other=%d | naiveFDR=%.3f mateAwareFDR=%.3f\n",
      label, n_sig, n_prim, n_mate, n_other,
      (n_mate + n_other) / n_sig, n_other / n_sig))
}

run_one <- function(seed) {
  d <- sim_dataset(seed)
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

  cat(sprintf("seed %d: n_tested=%d null_frac=%.4f\n",
      seed, length(p_obs), nf))
  breakdown(fdr_raw, is_true, is_shift_gene, "raw BH    ")
  breakdown(cal$fdr,  is_true, is_shift_gene, "calibrated")
}

seeds <- as.integer(commandArgs(trailingOnly = TRUE))
if (length(seeds) == 0) seeds <- 1:3
for (s in seeds) run_one(s)
cat("[done]\n")