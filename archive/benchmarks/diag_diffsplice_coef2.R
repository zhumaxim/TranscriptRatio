## CRITICAL FIX: diffSplice returns a 2-column matrix [(Intercept), groupcoef].
## All prior benchmarks took [,1] = INTERCEPT column (average-usage test, not
## the group contrast). The group contrast is [,2]. Re-run null diagnostic.
suppressMessages({library(data.table); library(edgeR); library(limma)})
set.seed(20261216)

sim_constrained <- function(G = 40, K = 6, n_per_group = 25, lib_mu = log(2e6)) {
  n <- 2L * n_per_group
  props <- matrix(NA_real_, nrow = G * K, ncol = G)
  for (g in seq_len(G)) {
    a <- stats::rgamma(K, shape = 1, rate = 1)
    props[1:K + (g - 1) * K, g] <- a / sum(a)
  }
  gene_total <- stats::rgamma(G, shape = 3, rate = 1) * 50
  lib <- exp(stats::rnorm(n, mean = lib_mu, sd = 0.4))
  lib <- pmin(pmax(lib, 1e5), 3e7)
  mu <- matrix(0, nrow = G * K, ncol = n)
  for (g in seq_len(G)) {
    rows <- 1:K + (g - 1) * K
    mu[rows, ] <- outer(props[rows, g] * gene_total[g], lib)
  }
  mu <- mu / max(mu) * 2e3
  mu[!is.finite(mu)] <- 0; mu[mu < 0] <- 0
  size <- 50; prob <- size / (size + mu)
  cnt <- matrix(stats::rnbinom(G * K * n, size = size, prob = prob), nrow = G * K)
  cnt[!is.finite(cnt) | is.na(cnt)] <- 0L
  storage.mode(cnt) <- "integer"
  cs <- colSums(cnt); bad <- which(cs == 0)
  if (length(bad)) {
    cnt[, bad] <- matrix(stats::rpois(10 * length(bad), 5), nrow = G * K)
    storage.mode(cnt[, bad]) <- "integer"
  }
  tx_ids <- paste0("G", rep(seq_len(G), each = K), "_TX", rep(seq_len(K), times = G))
  rownames(cnt) <- tx_ids; colnames(cnt) <- paste0("S", seq_len(n))
  list(counts = cnt,
       groups = factor(c(rep("ctrl", n_per_group), rep("case", n_per_group)),
                       levels = c("ctrl", "case")),
       gene_of_tx = rep(seq_len(G), each = K))
}

run_ds <- function(cnt, grp, got, robust = FALSE, legacy = FALSE, coef = 2L) {
  y <- edgeR::DGEList(counts = cnt)
  y <- edgeR::normLibSizes(y)
  design <- model.matrix(~grp)
  v <- edgeR::voomLmFit(y, design)
  ds <- limma::diffSplice(v, geneid = got, robust = robust, legacy = legacy,
                          verbose = FALSE)
  data.table(feat_p = as.numeric(ds$p.value[, coef]),
             feat_t = as.numeric(ds$t[, coef]),
             gene_simes = as.numeric(ds$gene.simes.p.value[, coef]),
             gene_bonf = as.numeric(ds$gene.bonferroni.p.value[, coef]),
             gene_F = as.numeric(ds$gene.F.p.value[, coef]))
}

alpha <- 0.05; n_rep <- 10
cat("=== CONSTRAINED NULL, group-contrast column [,2] ===\n")
for (rob in c(FALSE, TRUE)) {
  res <- list()
  for (r in seq_len(n_rep)) {
    s <- sim_constrained()
    d <- run_ds(s$counts, s$groups, s$gene_of_tx, robust = rob)
    d[, rep := r]; res[[r]] <- d
  }
  R <- rbindlist(res)
  gene_fdr <- R[, .(any_sig = any(feat_p < alpha)), by = .(rep)][, mean(any_sig)]
  cat(sprintf("robust=%-5s featFDR=%.4f featMaxT=%.1f | Simes=%.3f Bonf=%.3f gF=%.3f | geneAnySig=%.3f\n",
              rob, mean(R$feat_p < alpha), max(abs(R$feat_t)),
              mean(R$gene_simes < alpha), mean(R$gene_bonf < alpha),
              mean(R$gene_F < alpha), gene_fdr))
}
cat("\nDIAG3 DONE\n")
