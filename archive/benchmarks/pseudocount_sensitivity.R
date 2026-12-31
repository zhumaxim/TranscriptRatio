## P3-8: pseudocount sensitivity for CLR-based ratio testing.
## CLR is sensitive to zero/low entries; the package adds pseudo=0.01 (TPM scale)
## before proportioning and floors proportions at 1e-6 before log.
## Here we vary both knobs on a sparse, zero-inflated simulated matrix and
## report how the number of significant transcripts and effect sizes move.

suppressMessages({
  library(data.table); library(TranscriptRatio)
})

## --- simulate a sparse, zero-inflated TPM-like matrix (transcripts x samples) ---
set.seed(20261215)
G <- 30; K <- 6; n <- 40; tot <- G*K
tx_ids <- paste0("G", rep(1:G, each=K), "_TX", rep(1:K, times=G))
got <- rep(1:G, each=K)

## per-gene sparse base proportions (Dirichlet-like with low shape => spiky)
base_prop <- matrix(0, tot, G)
for (g in 1:G) {
  p <- rgamma(K, 0.7, 1); p <- p/sum(p)
  base_prop[1:K+(g-1)*K, g] <- p
}

## build samples x transcripts with per-sample gene-total noise + 15% exact zeros
mat_sim <- matrix(NA_real_, n, tot)
for (i in seq_len(n)) {
  full <- numeric(tot)
  for (g in 1:G) {
    rows <- 1:K + (g-1)*K
    full[rows] <- base_prop[rows, g] * stats::rgamma(1, shape=5, rate=1)
  }
  full[runif(tot) < 0.15] <- 0                 # 15% exact zeros (CLR stress)
  mat_sim[i, ] <- full
}
rownames(mat_sim) <- paste0("S", seq_len(n))   # rows = samples
colnames(mat_sim) <- tx_ids                     # cols = transcripts
base <- t(mat_sim)                             # transcripts x samples
grp <- factor(rep(c("ctrl","case"), each=n/2), levels=c("ctrl","case"))

## --- vary pseudo and floor ---
pseudo_grid <- c(1e-4, 1e-2, 0.1, 1)
floor_grid <- c(1e-8, 1e-6, 1e-4)

rows <- list()
for (ps in pseudo_grid) {
  for (fl in floor_grid) {
    res <- try(ratio_diff_test(base, grp, gene_of_tx = got,
                               pseudo = ps, floor = fl), silent = TRUE)
    if (inherits(res, "try-error")) {
      rows[[length(rows)+1]] <- data.table(pseudo=ps, floor=fl,
        n_sig=NA_real_, frac_sig=NA_real_, median_abs_logFC=NA_real_)
      next
    }
    p <- res$P.Value
    n_sig <- sum(p < 0.05, na.rm=TRUE)
    rows[[length(rows)+1]] <- data.table(
      pseudo=ps, floor=fl, n_sig=n_sig,
      frac_sig=n_sig/length(p),
      median_abs_logFC=median(abs(res$logFC), na.rm=TRUE))
  }
}
sens <- rbindlist(rows)
cat("=== pseudocount/floor sensitivity (sparse zero-inflated matrix) ===\n")
print(sens)
fwrite(sens, "D:/maxim/TranscriptRatio/benchmarks/pseudocount_sensitivity.csv")
cat("\nPseudocount sensitivity DONE\n")
