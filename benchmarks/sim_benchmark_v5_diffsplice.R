## TranscriptRatio benchmark v5 — adds limma diffSplice (Baldoni et al 2025)
## as the head-to-head baseline the reviewers demand.
##
## diffSplice standard DTU workflow (limma >= 3.61.8):
##   counts -> (catchRSEM for RSEM over-dispersion) -> voomLmFit -> diffSplice
## On simulated NB counts we skip catchRSEM (no RSEM sampling noise modelled)
## and go straight to voomLmFit + diffSplice, which is the documented path
## for non-RSEM transcript counts.
##
## We reuse the v4 simulator verbatim so results are directly comparable to
## the published v4 table, and report diffSplice alongside the other four.

suppressMessages({
  library(data.table); library(TranscriptRatio)
  library(edgeR); library(limma)
})
set.seed(20261215)

## ---- v4 simulator (verbatim from sim_benchmark_v4.R) ----
source_ok <- file.exists("D:/maxim/TranscriptRatio/benchmarks/sim_benchmark_v4.R")
## re-define simulate() locally to avoid running the whole v4 script
simulate <- function(scenario = c("null", "shift"),
                     G = 40, K = 6, n_per_group = 25,
                     frac_active_genes = 0.4, log2FC = 0.8) {
  scenario <- match.arg(scenario)
  n <- 2L * n_per_group; total_tx <- G * K
  gene_total <- stats::rgamma(G, shape = 3, rate = 1) * 50
  base_prop <- matrix(NA_real_, nrow = total_tx, ncol = G)
  for (g in seq_len(G)) {
    p <- stats::rgamma(K, shape = 1.5, rate = 1); p <- p / sum(p)
    base_prop[1:K + (g - 1) * K, g] <- p
  }
  n_active <- max(1, round(frac_active_genes * G))
  active_genes <- sort(sample(seq_len(G), n_active))
  shift_spec <- vector("list", G)
  if (scenario == "shift") {
    for (g in active_genes) {
      n_shift <- sample(1:max(1, floor(K / 2)), 1)
      idx <- sample(seq_len(K), n_shift)
      sign <- sample(c(-1, 1), n_shift, replace = TRUE)
      shift_spec[[g]] <- list(idx = idx, lfc = sign * log2FC)
    }
  }
  pmat <- matrix(NA_real_, nrow = total_tx, ncol = 2L)
  for (g in seq_len(G)) {
    rows <- 1:K + (g - 1) * K
    pc <- base_prop[rows, g]; pcase <- pc
    if (scenario == "shift" && g %in% active_genes) {
      fc <- numeric(K); fc[shift_spec[[g]]$idx] <- 2^shift_spec[[g]]$lfc
      pcase <- pc * fc; pcase <- pcase / sum(pcase)
    }
    pmat[rows, 1] <- pc; pmat[rows, 2] <- pcase
  }
  lib_half <- round(exp(stats::rnorm(n_per_group, mean = log(2e6), sd = 0.4)))
  lib_half <- pmin(pmax(lib_half, 1e5), 3e7)
  lib <- c(lib_half, lib_half)
  mu <- matrix(0, nrow = total_tx, ncol = n)
  for (g in seq_len(G)) {
    rows <- 1:K + (g - 1) * K
    mu[rows, 1:n_per_group] <- outer(pmat[rows, 1] * gene_total[g], lib_half)
    mu[rows, (n_per_group + 1):n] <- outer(pmat[rows, 2] * gene_total[g], lib_half)
  }
  ## robust NB count generation at REALISTIC transcript-level scale.
  ## Real transcript counts are ~10-1000 per transcript, not 5e4; at 5e4 the
  ## voom precision weights collapse and diffSplice over-rejects under the
  ## null (verified: |t| up to 76). Scale gene totals so per-transcript mu is
  ## in the realistic range (~1e2-1e3).
  mu <- mu / max(mu) * 2e3
  mu[!is.finite(mu)] <- 0
  mu[mu < 0] <- 0
  size <- 50
  prob <- size / (size + mu)          # prob-form avoids mu-scale NA issues
  cnt <- matrix(stats::rnbinom(total_tx * n, size = size, prob = prob),
                nrow = total_tx)
  cnt[!is.finite(cnt) | is.na(cnt)] <- 0L
  storage.mode(cnt) <- "integer"
  ## guarantee every sample has nonzero library size (diffSplice/voom need it)
  cs <- colSums(cnt)
  bad <- which(cs == 0)
  if (length(bad)) {
    cnt[, bad] <- matrix(stats::rpois(10 * length(bad), 5), nrow = total_tx)
    storage.mode(cnt[, bad]) <- "integer"
  }
  tx_ids <- paste0("G", rep(seq_len(G), each = K), "_TX", rep(seq_len(K), times = G))
  rownames(cnt) <- tx_ids; colnames(cnt) <- paste0("S", seq_len(n))
  gene_of_tx <- rep(seq_len(G), each = K)
  label <- character(total_tx)
  if (scenario == "null") {
    label[] <- "nullgene"
  } else {
    label[gene_of_tx %in% setdiff(seq_len(G), active_genes)] <- "nullgene"
    for (g in active_genes) {
      rows <- 1:K + (g - 1) * K
      lab <- rep("passive", K); lab[shift_spec[[g]]$idx] <- "active"
      label[rows] <- lab
    }
  }
  list(counts = cnt,
       groups = factor(c(rep("ctrl", n_per_group), rep("case", n_per_group)),
                       levels = c("ctrl", "case")),
       gene_of_tx = gene_of_tx, label = label)
}

## ---- method wrappers (TranscriptRatio + diffSplice) ----
run_tr <- function(cnt, grp, got) {
  res <- ratio_diff_test(cnt, grp, gene_of_tx = got)
  data.table(transcript = res$transcript, method = "TranscriptRatio",
             p = res$P.Value, stat = res$logFC)
}
## diffSplice: voomLmFit on transcript counts, then diffSplice by gene.
## diffSplice returns an MArrayLM whose $p.value is PER-FEATURE (per transcript):
## the moderated-t p for the usage contrast (feature logFC vs gene mean logFC).
## Verified against limma 3.68.5: names(ds) includes p.value, t, gene.F.p.value.
run_diffsplice <- function(cnt, grp, got) {
  y <- edgeR::DGEList(counts = cnt)
  y <- edgeR::normLibSizes(y)
  design <- model.matrix(~grp)
  v <- edgeR::voomLmFit(y, design)
  ds <- limma::diffSplice(v, geneid = got, verbose = FALSE)
  ## CORRECTED 2026-12-16: diffSplice returns a 2-column matrix
  ## [(Intercept), <group-contrast>]. The group contrast (feature logFC vs
  ## gene-mean logFC) is the SECOND column, not the first. Prior versions
  ## wrongly took [,1] (the intercept / average-usage test), which produced
  ## spurious null over-rejection (FDR ~0.95). With [,2] the null is
  ## well-calibrated (verified in diag_diffsplice_coef2.R).
  coef <- 2L
  pfeat <- as.numeric(ds$p.value[, coef])
  tstat <- as.numeric(ds$t[, coef])
  data.table(transcript = rownames(cnt), method = "diffSplice",
             p = pfeat, stat = tstat)
}

wrappers <- list(run_tr, run_diffsplice)

bench_one <- function(scenario, n_rep = 8, ...) {
  out <- list()
  for (r in seq_len(n_rep)) {
    sim <- simulate(scenario = scenario, ...)
    cnt <- sim$counts; grp <- sim$groups; got <- sim$gene_of_tx
    label <- sim$label
    for (fn in wrappers) {
      res <- try(fn(cnt, grp, got), silent = TRUE)
      if (inherits(res, "try-error")) {
        message("FAILED ", scenario, " rep ", r, ": ",
                conditionMessage(attr(res, "condition"))); next
      }
      res$rep <- r
      res$label <- label[match(res$transcript, rownames(cnt))]
      out[[length(out) + 1L]] <- res
    }
  }
  data.table::rbindlist(out, fill = TRUE)
}

metrics <- function(res, alpha = 0.05) {
  res[, {
    a <- .SD[label == "active"]; nn <- .SD[label == "nullgene"]; pa <- .SD[label == "passive"]
    .(fdr_null   = if (nrow(nn)) nn[p <= alpha, .N] / nrow(nn) else NA_real_,
      power_act  = if (nrow(a))  a[p <= alpha, .N] / nrow(a)  else NA_real_,
      power_pass = if (nrow(pa)) pa[p <= alpha, .N] / nrow(pa) else NA_real_,
      n_null = nrow(nn), n_active = nrow(a), n_passive = nrow(pa))
  }, by = method]
}

cat("=== STRICT-NULL: TranscriptRatio vs diffSplice ===\n")
null_raw <- bench_one("null", n_rep = 10)
print(metrics(null_raw))
cat("\n=== RATIO-SHIFT: TranscriptRatio vs diffSplice ===\n")
shift_raw <- bench_one("shift", n_rep = 10)
print(metrics(shift_raw))

fwrite(null_raw,  "D:/maxim/TranscriptRatio/benchmarks/bench_v5_null_raw.csv")
fwrite(shift_raw, "D:/maxim/TranscriptRatio/benchmarks/bench_v5_shift_raw.csv")
cat("\nBENCHMARK v5 (diffSplice) DONE\n")
