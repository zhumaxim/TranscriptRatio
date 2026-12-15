## TranscriptRatio Phase 2 benchmark (v4) — clean two-scenario design
##
## Scenario STRICT-NULL: identical expected counts in both groups (same
##   proportions AND same gene totals AND same library sizes); only independent
##   NB sampling noise differs. Measures type-I error (FDR) of every method.
##   Naive total-expression methods AND ratio methods should both be ~5%.
##
## Scenario RATIO-SHIFT: gene-level totals and library sizes are matched
##   between groups; ONLY the within-gene transcript proportions change for a
##   subset of "active" transcripts (renormalised so each gene's total is
##   preserved). Naive total-expression methods see NO gene-level change and
##   should miss the signal / be confused; ratio methods should detect it.
##
## This isolates the framework's claim: it tests *proportions*, not totals.

suppressMessages({
  library(data.table); library(TranscriptRatio); library(edgeR)
  library(DESeq2); library(DRIMSeq); library(DEXSeq)
})
set.seed(20261215)

simulate <- function(scenario = c("null", "shift"),
                     G = 40, K = 6, n_per_group = 25,
                     frac_active_genes = 0.4, log2FC = 0.8) {
  scenario <- match.arg(scenario)
  n <- 2L * n_per_group; total_tx <- G * K

  # gene-level base proportions (Dirichlet-like) and gene totals
  gene_total <- stats::rgamma(G, shape = 3, rate = 1) * 50
  base_prop <- matrix(NA_real_, nrow = total_tx, ncol = G)
  for (g in seq_len(G)) {
    p <- stats::rgamma(K, shape = 1.5, rate = 1); p <- p / sum(p)
    base_prop[1:K + (g - 1) * K, g] <- p
  }

  # which transcripts get an active proportion shift (only in shift scenario)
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

  # expected proportion matrix (total_tx x 2: ctrl, case)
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

  # MATCH library sizes between groups (same set, used for both) so that
  # gene-level totals are identical across groups; only proportions differ.
  lib_half <- round(exp(stats::rnorm(n_per_group, mean = log(2e6), sd = 0.4)))
  lib_half <- pmin(pmax(lib_half, 1e5), 3e7)
  lib <- c(lib_half, lib_half)

  mu <- matrix(0, nrow = total_tx, ncol = n)
  for (g in seq_len(G)) {
    rows <- 1:K + (g - 1) * K
    mu[rows, 1:n_per_group] <- outer(pmat[rows, 1] * gene_total[g], lib_half)
    mu[rows, (n_per_group + 1):n] <- outer(pmat[rows, 2] * gene_total[g], lib_half)
  }
  mu <- mu / max(mu) * 5e4
  mu[!is.finite(mu)] <- 0

  cnt <- matrix(stats::rnbinom(total_tx * n, size = 50, mu = as.vector(mu)),
                nrow = total_tx)
  cnt[!is.finite(cnt) | is.na(cnt)] <- 0L
  storage.mode(cnt) <- "integer"

  tx_ids <- paste0("G", rep(seq_len(G), each = K), "_TX", rep(seq_len(K), times = G))
  rownames(cnt) <- tx_ids; colnames(cnt) <- paste0("S", seq_len(n))
  gene_of_tx <- rep(seq_len(G), each = K)

  # truth labels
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

## ---------------- method wrappers ----------------
run_tr <- function(cnt, grp, got) {
  res <- ratio_diff_test(cnt, grp, gene_of_tx = got)
  data.table(transcript = res$transcript, method = "TranscriptRatio",
             p = res$P.Value, stat = res$logFC)
}
run_edgeR <- function(cnt, grp, got) {
  y <- edgeR::DGEList(counts = cnt); y <- edgeR::normLibSizes(y)
  design <- model.matrix(~grp)
  y <- edgeR::estimateDisp(y, design)
  fit <- edgeR::glmQLFit(y, design)
  qlf <- edgeR::glmQLFTest(fit, coef = 2)
  tt <- topTags(qlf, n = Inf, sort.by = "none")$table
  data.table(transcript = rownames(tt), method = "edgeR_QLF",
             p = tt$PValue, stat = tt$logFC)
}
run_deseq2 <- function(cnt, grp, got) {
  cd <- data.frame(grp = grp)
  dds <- DESeqDataSetFromMatrix(countData = cnt, colData = cd, design = ~grp)
  dds <- DESeq(dds, quiet = TRUE)
  nm <- DESeq2::resultsNames(dds)
  r <- DESeq2::results(dds, name = nm[grepl("grp", nm)][1])
  data.table(transcript = rownames(r), method = "DESeq2",
             p = r$pvalue, stat = r$log2FoldChange)
}
run_drimseq <- function(cnt, grp, got) {
  cdf <- as.data.frame(cnt)
  cdf$gene_id <- sub("_TX.*$", "", rownames(cnt))
  cdf$feature_id <- rownames(cnt)
  cdf <- cdf[, c("gene_id", "feature_id", colnames(cnt))]
  sdf <- data.frame(sample_id = colnames(cnt), group = grp)
  d <- dmDSdata(counts = cdf, samples = sdf)
  design <- model.matrix(~grp)
  d <- dmFilter(d, min_samps_feature_expr = 5, min_feature_expr = 10,
                min_samps_gene_expr = 5, min_gene_expr = 50)
  d <- dmPrecision(d, design = design, verbose = 0,
                   prec_moderation = "none", common_precision = FALSE,
                   genewise_precision = TRUE)
  d <- dmFit(d, design = design, verbose = 0)
  d <- dmTest(d, coef = 2, verbose = 0)
  res <- as.data.frame(results(d, level = "feature"))
  idx <- match(rownames(cnt), res$feature_id)
  data.table(transcript = rownames(cnt), method = "DRIMSeq",
             p = res$pvalue[idx], stat = res$lr[idx])
}
run_dexseq <- function(cnt, grp, got) {
  gid <- sub("_TX.*$", "", rownames(cnt))
  sd <- data.frame(row.names = colnames(cnt), condition = grp)
  dxd <- DEXSeqDataSet(countData = cnt, sampleData = sd,
                       featureID = rownames(cnt), groupID = gid)
  dxd <- estimateSizeFactors(dxd)
  dxd <- estimateDispersions(dxd)
  dxd <- testForDEU(dxd)
  res <- as.data.frame(DEXSeqResults(dxd))
  idx <- match(rownames(cnt), res$featureID)
  data.table(transcript = rownames(cnt), method = "DEXSeq_FLX",
             p = res$pvalue[idx], stat = res$stat[idx])
}

wrappers <- list(run_tr, run_edgeR, run_deseq2, run_drimseq, run_dexseq)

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
                deparse(substitute(fn))[1], " -> ",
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

cat("=== STRICT-NULL (identical expected counts; type-I error / FDR) ===\n")
null_raw <- bench_one("null", n_rep = 10)
null_m <- metrics(null_raw)
print(null_m)
cat("\n=== RATIO-SHIFT (only proportions change; totals matched) ===\n")
shift_raw <- bench_one("shift", n_rep = 10)
shift_m <- metrics(shift_raw)
print(shift_m)

fwrite(null_raw,  "D:/maxim/TranscriptRatio/benchmarks/bench_v4_null_raw.csv")
fwrite(shift_raw, "D:/maxim/TranscriptRatio/benchmarks/bench_v4_shift_raw.csv")
fwrite(null_m,  "D:/maxim/TranscriptRatio/benchmarks/bench_v4_null.csv")
fwrite(shift_m, "D:/maxim/TranscriptRatio/benchmarks/bench_v4_shift.csv")
cat("\nBENCHMARK v4 DONE\n")
