## Diagnostic: why does diffSplice over-reject under the v5 strict null?
##
## Hypothesis from reviewer: the v5 simulator generates INDEPENDENT NB counts
## per transcript (no within-gene sum-to-one proportion constraint). Real DTU
## data has multinomial-like proportion structure. diffSplice's contrast
## (feature logFC vs gene-mean logFC) may be amplified by the unconstrained
## noise. Test: re-simulate strict null with a PROPORTION-CONSTRAINED
## (Dirichlet-multinomial style) generator and re-run diffSplice.
##
## Also test: robust=TRUE in voomLmFit, and different K (transcripts/gene).
suppressMessages({library(data.table); library(edgeR); library(limma)})
set.seed(20261216)

## ---- proportion-constrained null simulator ----
## G genes, K transcripts each; per-gene Dirichlet proportions (fixed per
## gene, shared across samples); per-sample gene total ~ lognormal; counts =
## gene_total * proportion * lib, with NB dispersion. This mimics real DTU
## data where within-gene proportions sum to 1.
sim_constrained <- function(G = 40, K = 6, n_per_group = 25, lib_mu = log(2e6)) {
  n <- 2L * n_per_group
  ## Dirichlet proportions per gene (alpha=1 -> flat Dirichlet)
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
  ## scale to realistic per-transcript mu (~1e2-1e3), same as v5
  mu <- mu / max(mu) * 2e3
  mu[!is.finite(mu)] <- 0; mu[mu < 0] <- 0
  size <- 50
  prob <- size / (size + mu)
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
  gene_of <- rep(seq_len(G), each = K)
  grp <- factor(c(rep("ctrl", n_per_group), rep("case", n_per_group)),
                levels = c("ctrl", "case"))
  list(counts = cnt, groups = grp, gene_of_tx = gene_of)
}

run_diffsplice <- function(cnt, grp, got, normalize.method = "TMM") {
  y <- edgeR::DGEList(counts = cnt)
  if (normalize.method != "none") y <- edgeR::normLibSizes(y, normalize.method = normalize.method)
  design <- model.matrix(~grp)
  v <- edgeR::voomLmFit(y, design)
  ds <- limma::diffSplice(v, geneid = got)
  data.table(p = as.numeric(ds$p.value[, 1]), t = as.numeric(ds$t[, 1]))
}

alpha <- 0.05
n_rep <- 10

cat("=== A. v5-style INDEPENDENT NB null (reproduction) ===\n")
## reuse v5 simulator logic inline (independent NB per transcript)
sim_indep <- function(G = 40, K = 6, n_per_group = 25) {
  n <- 2L * n_per_group
  gene_total <- stats::rgamma(G, shape = 3, rate = 1) * 50
  base_prop <- matrix(NA_real_, nrow = G * K, ncol = G)
  for (g in seq_len(G)) {
    p <- stats::rgamma(K, shape = 1.5, rate = 1); p <- p / sum(p)
    base_prop[1:K + (g - 1) * K, g] <- p
  }
  lib <- exp(stats::rnorm(n, mean = log(2e6), sd = 0.4))
  lib <- pmin(pmax(lib, 1e5), 3e7)
  mu <- matrix(0, nrow = G * K, ncol = n)
  for (g in seq_len(G)) {
    rows <- 1:K + (g - 1) * K
    mu[rows, ] <- outer(base_prop[rows, g] * gene_total[g], lib)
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

resA <- list()
for (r in seq_len(n_rep)) {
  s <- sim_indep()
  d <- run_diffsplice(s$counts, s$groups, s$gene_of_tx)
  d[, rep := r]; resA[[r]] <- d
}
A <- rbindlist(resA)
cat("indep-null diffSplice FDR:", mean(A$p < alpha), " max|t|:", max(abs(A$t)), "\n")

cat("\n=== B. PROPORTION-CONSTRAINED (Dirichlet) null ===\n")
resB <- list()
for (r in seq_len(n_rep)) {
  s <- sim_constrained()
  d <- run_diffsplice(s$counts, s$groups, s$gene_of_tx)
  d[, rep := r]; resB[[r]] <- d
}
B <- rbindlist(resB)
cat("constrained-null diffSplice FDR:", mean(B$p < alpha), " max|t|:", max(abs(B$t)), "\n")

cat("\n=== C. constrained null + no normalisation (none) ===\n")
resC <- list()
for (r in seq_len(n_rep)) {
  s <- sim_constrained()
  d <- run_diffsplice(s$counts, s$groups, s$gene_of_tx, normalize.method = "none")
  d[, rep := r]; resC[[r]] <- d
}
C <- rbindlist(resC)
cat("constrained-null no-norm diffSplice FDR:", mean(C$p < alpha), " max|t|:", max(abs(C$t)), "\n")

cat("\n=== D. K=12 transcripts/gene, constrained null ===\n")
resD <- list()
for (r in seq_len(n_rep)) {
  s <- sim_constrained(G = 20, K = 12)
  d <- run_diffsplice(s$counts, s$groups, s$gene_of_tx)
  d[, rep := r]; resD[[r]] <- d
}
D <- rbindlist(resD)
cat("K=12 constrained-null diffSplice FDR:", mean(D$p < alpha), " max|t|:", max(abs(D$t)), "\n")

fwrite(A, "D:/maxim/TranscriptRatio/benchmarks/diag_null_indep.csv")
fwrite(B, "D:/maxim/TranscriptRatio/benchmarks/diag_null_constrained.csv")
fwrite(C, "D:/maxim/TranscriptRatio/benchmarks/diag_null_constrained_robust.csv")
fwrite(D, "D:/maxim/TranscriptRatio/benchmarks/diag_null_K12.csv")
cat("\nDIAGNOSTIC DONE\n")
