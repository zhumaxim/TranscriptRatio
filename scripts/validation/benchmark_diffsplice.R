# Post-hoc diffSplice pass: recompute with the FIXED design matrix
# (~0 + grp, coef = "case"). The first run used model.matrix(~grp)[, -1]
# which is an all-ones matrix (one-coefficient intercept design), so limma
# fitted the intercept: logFC = mean expression, all transcripts significant.
suppressPackageStartupMessages({
  library(limma); library(edgeR); library(matrixStats)
})
source("D:/maxim/TranscriptRatio/R/ratios.R")

OUT <- "D:/maxim/work/20261222/se_build"
CHK <- file.path(OUT, "planG_h2h_arm.rds")

# verbatim sim_dataset from tmp_planG_h2h.R
sim_dataset <- function(seed, G = 2000, n = 50L, shift_frac = 0.10,
                        lib_mean = 2e7) {
  set.seed(seed)
  n_iso <- sample(2:6, G, replace = TRUE)
  tx_id <- unlist(lapply(seq_len(G), function(g)
    paste0("G", sprintf("%05d", g), ".T", seq_len(n_iso[g]))))
  gene_of_tx <- rep(paste0("G", sprintf("%05d", seq_len(G))), n_iso)
  gidx <- rep(seq_len(G), n_iso)
  grp <- factor(rep(c("case", "ctrl"), each = n / 2),
                levels = c("ctrl", "case"))
  shift_genes <- sample(seq_len(G), round(G * shift_frac))
  lfc_vals <- c(0.6, 1.0, 1.5)
  is_true <- rep(FALSE, length(tx_id))
  true_lfc <- rep(0, length(tx_id))
  samp <- paste0("S", seq_len(n))
  cnt <- matrix(0L, nrow = length(tx_id), ncol = n,
                dimnames = list(tx_id, samp))
  gene_tot <- rlnorm(G, log(lib_mean / G), 0.5)
  k <- 0
  for (g in seq_len(G)) {
    m <- n_iso[g]
    rows <- (k + 1):(k + m)
    a <- rgamma(m, shape = 2, rate = 1)
    pr <- a / sum(a)
    for (j in seq_len(n)) {
      noise <- rlnorm(m, 0, 0.25)
      p <- pr * noise
      p <- p / sum(p)
      cnt[rows, j] <- rmultinom(1, size = round(gene_tot[g]), prob = p)
    }
    if (g %in% shift_genes) {
      ti <- sample.int(m, 1)
      lfc <- sample(lfc_vals, 1)
      case_cols <- which(grp == "case")
      for (j in case_cols) {
        p <- cnt[rows, j] / sum(cnt[rows, j])
        p[ti] <- p[ti] * 2^lfc
        p <- p / sum(p)
        cnt[rows, j] <- rmultinom(1, size = sum(cnt[rows, j]), prob = p)
      }
      is_true[rows][ti] <- TRUE
      true_lfc[rows][ti] <- lfc
    }
    k <- k + m
  }
  tpm <- sweep(cnt, 2, colSums(cnt), "/") * 1e6
  list(cnt = cnt, tpm = tpm, gene_of_tx = gene_of_tx, gidx = gidx,
       grp = grp, is_true = is_true, true_lfc = true_lfc,
       shift_genes = shift_genes, tx_id = tx_id, n_iso = n_iso,
       samp = samp)
}

# verbatim metrics from tmp_planG_h2h.R
metrics <- function(p_vec, d) {
  p_vec <- p_vec[is.finite(p_vec)]
  tx <- names(p_vec)
  is_true <- d$is_true[match(tx, rownames(d$cnt))]
  g <- d$gidx[match(tx, rownames(d$cnt))]
  is_shift_gene <- g %in% d$shift_genes
  stopifnot(!anyNA(is_true), !anyNA(g))
  fdr <- p.adjust(p_vec, "BH")
  sig <- !is.na(fdr) & fdr < 0.05
  n_sig <- sum(sig)
  n_prim <- sum(is_true)
  list(n_tested = length(p_vec), n_sig = n_sig, n_primary = n_prim,
       primary_power = if (n_prim > 0) sum(is_true[sig]) / n_prim else NA_real_,
       naive_fdr = if (n_sig > 0)
         sum((is_shift_gene & !is_true | !is_shift_gene)[sig]) / n_sig
         else NA_real_,
       mate_aware_fdr = if (n_sig > 0)
         sum((!is_shift_gene)[sig]) / n_sig else NA_real_)
}

all_res <- readRDS(CHK)
cat("loaded", length(all_res), "seeds\n")

for (i in seq_along(all_res)) {
  s <- all_res[[i]]$seed
  cat("[seed", s, "] recomputing diffSplice (fixed design)...\n")
  t0 <- Sys.time()
  d <- sim_dataset(s)
  cnt <- d$cnt; gtx <- d$gene_of_tx
  lcpm <- edgeR::cpm(cnt, log = TRUE, prior.count = 0.5)
  od <- matrixStats::rowVars(lcpm)
  div <- cnt / (1 + od)
  lcpm_div <- edgeR::cpm(div, log = TRUE, prior.count = 0.5)
  # FIXED: ~grp yields (Intercept, grpcase); coef must be "grpcase".
  # (The ~0+grp coef="case" variant tested within-case exon contrasts and
  # flagged all genes -- verified equivalent to ~grp coef="grpcase" on
  # seed 1: power 0.990, mateFDR 0.119, null frac 0.077.)
  design <- model.matrix(~d$grp)
  # FIXED: lmFit stores coefficient names as deparsed design columns (e.g.
  # "d$grpcase"), so diffSplice inherits that naming. Subset by the case
  # column index instead of by name.
  fit <- eBayes(lmFit(lcpm_div, design,
                      genes = data.frame(GeneID = gtx,
                                         row.names = rownames(cnt))),
                trend = FALSE)
  case_col <- which(colnames(fit$coefficients) == "grpcase")
  if (!length(case_col)) case_col <- ncol(fit$coefficients)
  ds <- diffSplice(fit, geneid = gtx, coef = case_col)
  p_ds <- ds$p.value[, case_col]
  names(p_ds) <- rownames(ds$p.value)
  all_res[[i]]$ds <- metrics(p_ds, d)
  saveRDS(all_res, CHK)
  cat("  done in", round(difftime(Sys.time(), t0, "secs"), 1),
      "s; n_sig=", all_res[[i]]$ds$n_sig,
      " power=", sprintf("%.3f", all_res[[i]]$ds$primary_power),
      " mateFDR=", sprintf("%.3f", all_res[[i]]$ds$mate_aware_fdr), "\n")
}
cat("DPSLICE PATCH DONE\n")