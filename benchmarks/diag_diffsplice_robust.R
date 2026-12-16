## Test diffSplice robust / legacy / gene-level tests on the constrained null.
## Goal: does the CORRECT invocation fix the null over-rejection?
suppressMessages({library(data.table); library(edgeR); library(limma)})
set.seed(20261216)
source_lines <- readLines("D:/maxim/TranscriptRatio/benchmarks/diag_diffsplice_null_cause.R")
## re-define sim_constrained here (self-contained)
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

alpha <- 0.05; n_rep <- 10

run_ds <- function(cnt, grp, got, robust = FALSE, legacy = FALSE) {
  y <- edgeR::DGEList(counts = cnt)
  y <- edgeR::normLibSizes(y)
  design <- model.matrix(~grp)
  v <- edgeR::voomLmFit(y, design)
  ds <- limma::diffSplice(v, geneid = got, robust = robust, legacy = legacy,
                          verbose = FALSE)
  R <- data.table(feat_p = as.numeric(ds$p.value[, 1]),
                  feat_t = as.numeric(ds$t[, 1]),
                  gene_simes = as.numeric(ds$gene.simes.p.value[, 1]),
                  gene_bonf = as.numeric(ds$gene.bonferroni.p.value[, 1]),
                  gene_F = as.numeric(ds$gene.F.p.value[, 1]))
  R
}

configs <- list(
  list(name = "default (robust=F, legacy=F)", robust = FALSE, legacy = FALSE),
  list(name = "robust=TRUE",                  robust = TRUE,  legacy = FALSE),
  list(name = "legacy=TRUE",                  robust = FALSE, legacy = TRUE),
  list(name = "robust=TRUE + legacy=TRUE",    robust = TRUE,  legacy = TRUE)
)

for (cfg in configs) {
  res <- list()
  for (r in seq_len(n_rep)) {
    s <- sim_constrained()
    d <- run_ds(s$counts, s$groups, s$gene_of_tx, cfg$robust, cfg$legacy)
    d[, rep := r]; res[[r]] <- d
  }
  R <- rbindlist(res)
  ## gene-level: per replicate, fraction of GENES with min feature p < alpha
  gene_fdr <- R[, .(any_sig = any(feat_p < alpha)), by = .(rep)][, mean(any_sig)]
  cat(sprintf("%-32s featFDR=%.3f featMaxT=%.1f | Simes=%.3f Bonf=%.3f gF=%.3f | geneAnySig=%.3f\n",
              cfg$name, mean(R$feat_p < alpha), max(abs(R$feat_t)),
              mean(R$gene_simes < alpha), mean(R$gene_bonf < alpha),
              mean(R$gene_F < alpha), gene_fdr))
}
cat("\nNOTE: featFDR uses per-transcript p (240 tests); gene-level tests are",
    "one per gene (40 tests). geneAnySig = fraction of genes with >=1 tx p<0.05.\n")
cat("DIAG2 DONE\n")
