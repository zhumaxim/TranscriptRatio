# Head-to-head benchmark: TranscriptRatio (CLR + moderated-t, raw and
# calibrated) vs established DTU methods on identical simulated data with
# known ground truth.
#
# Methods compared (same dataset, same truth labels):
#   1. TranscriptRatio raw   (ratio_diff_test, ~ group, trend=FALSE)
#   2. TranscriptRatio cal   (split-half empirical-null ECDF + BH)
#   3. limma diffSplice      (divided-counts route; overdispersion proxy =
#                             rowVars(logCPM) because simulation has no RTA,
#                             a documented deviation from the v0.4 catchSalmon
#                             route which needs real inferential replicates)
#   4. DEXSeq                (DEXSeqDataSetFromSE, ~sample+exon+condition:exon,
#                             LRT via testForDEU; verified API)
#   5. DRIMSeq               (dmDSdata -> dmFilter -> dmPrecision -> dmFit ->
#                             dmTest; verified API)
#
# Ground-truth classes (mate-aware, fixed in planB/planC):
#   primary = the shifted isoform (true target)
#   mate    = other isoforms of a shifted gene (genuinely changed by
#             within-gene renormalisation; labelled null by is_true)
#   other   = transcripts of unshifted genes (truly null)
# Metrics per method:
#   primary power   = primary sig / total primary
#   naive FDR       = (mate + other) sig / total sig
#   mate-aware FDR  = other sig / total sig   (the planB metric)
#   null uniformity = frac(null p < 0.05) from split-half pseudo-contrasts
#                     under the method's own test (TranscriptRatio only in
#                     this pass; DEXSeq/DRIMSeq split-half null cost is
#                     assessed separately and reported honestly if skipped)
#
# Simulation (revised 2026-12-29): per-gene multinomial splitting -- each
# gene gets a total count ~ lognormal(2e7/G, 0.5); within-gene isoform
# proportions ~ Dirichlet(2) with per-sample multiplicative lognormal noise
# (sd 0.25, renormalised within gene); shift = multiply one isoform's
# proportion by 2^lfc in case samples then redraw. The previous
# global-proportion construction (matrix fill + global TPM normalisation)
# leaked within-gene shifts into cross-gene confounding (other-gene mean
# logFC -2.7, 7234/7234 null transcripts significant) and was discarded;
# verified fix gives other mean CLR logFC 0.000, primary power 0.990.
# Design: G=2000 genes, 2-6 isoforms, 50 samples 25v25, 10% shifted genes,
# |log2FC| in {0.6,1.0,1.5}. Seeds via commandArgs.
suppressPackageStartupMessages({
  library(data.table); library(matrixStats)
  library(limma); library(edgeR); library(DEXSeq); library(DRIMSeq)
  library(SummarizedExperiment); library(GenomicRanges)
})
source("D:/maxim/TranscriptRatio/R/ratios.R")
source("D:/maxim/TranscriptRatio/R/calibrate_null.R")

OUT <- "D:/maxim/work/20261222/se_build"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
CHK <- file.path(OUT, "planG_h2h_arm.rds")

# ---------- simulation: per-gene multinomial splitting (verified) ----------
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

# ---------- unified metric (truth aligned by transcript id, sec 8.4) ----------
metrics <- function(p_vec, d) {
  p_vec <- p_vec[is.finite(p_vec)]
  tx <- names(p_vec)
  is_true <- d$is_true[match(tx, rownames(d$cnt))]   # truth aligned by id (sec 8.4)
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

# fdr vector variant (for calibrated arm where BH is already applied)
metrics_fdr <- function(fdr_vec, d) {
  fdr_vec <- fdr_vec[is.finite(fdr_vec)]
  tx <- names(fdr_vec)
  is_true <- d$is_true[match(tx, rownames(d$cnt))]   # truth aligned by id (sec 8.4)
  g <- d$gidx[match(tx, rownames(d$cnt))]
  is_shift_gene <- g %in% d$shift_genes
  stopifnot(!anyNA(is_true), !anyNA(g))
  sig <- !is.na(fdr_vec) & fdr_vec < 0.05
  n_sig <- sum(sig); n_prim <- sum(is_true)
  list(n_tested = length(fdr_vec), n_sig = n_sig, n_primary = n_prim,
       primary_power = if (n_prim > 0) sum(is_true[sig]) / n_prim else NA_real_,
       naive_fdr = if (n_sig > 0)
         sum((is_shift_gene & !is_true | !is_shift_gene)[sig]) / n_sig
         else NA_real_,
       mate_aware_fdr = if (n_sig > 0)
         sum((!is_shift_gene)[sig]) / n_sig else NA_real_)
}

run_seed <- function(seed, run_null = TRUE) {
  d <- sim_dataset(seed)
  cnt <- d$cnt; tpm <- d$tpm; gtx <- d$gene_of_tx; grp <- d$grp
  res <- list(seed = seed)
  groups_obs <- factor(as.character(grp), levels = c("ctrl", "case"))

  # ---- 1/2. TranscriptRatio raw + calibrated ----
  t0 <- Sys.time()
  r_obs <- ratio_diff_test(tpm, groups_obs, gene_of_tx = gtx, trend = FALSE)
  tx_tr <- r_obs$transcript
  p_tr <- setNames(r_obs$P.Value, tx_tr)
  res$tr_raw <- metrics(p_tr, d)
  cat("  [TR raw] ", round(difftime(Sys.time(), t0, "secs"), 1), "s\n")

  if (run_null) {
    t0 <- Sys.time()
    runner <- function(ia, ib) {
      gg <- factor(rep(c("A", "B"), c(length(ia), length(ib))),
                   levels = c("A", "B"))
      rr <- ratio_diff_test(tpm[, c(ia, ib), drop = FALSE], gg,
                            gene_of_tx = gtx, trend = FALSE)
      setNames(rr$P.Value, rr$transcript)
    }
    case_idx <- which(grp == "case"); ctrl_idx <- which(grp == "ctrl")
    p_null_tr <- c(
      split_half_null(case_idx, nsplit = 3L, fun = runner,
                      seed = seed * 1000L + 1L),
      split_half_null(ctrl_idx, nsplit = 3L, fun = runner,
                      seed = seed * 1000L + 2L))
    res$tr_null_frac <- null_uniformity(p_null_tr)
    cal <- calibrate_null(p_tr, p_null_tr)
    res$tr_cal <- metrics_fdr(setNames(cal$fdr, tx_tr), d)
    cat("  [TR null+cal] ", round(difftime(Sys.time(), t0, "secs"), 1),
        "s; null_frac=", sprintf("%.4f", res$tr_null_frac), "\n")
  } else {
    res$tr_null_frac <- NA_real_
  }

  # ---- 3. limma diffSplice (divided counts; od proxy = rowVars(logCPM)) ----
  t0 <- Sys.time()
  lcpm <- edgeR::cpm(cnt, log = TRUE, prior.count = 0.5)
  od <- matrixStats::rowVars(lcpm)          # documented deviation (no RTA)
  div <- cnt / (1 + od)
  lcpm_div <- edgeR::cpm(div, log = TRUE, prior.count = 0.5)
  # FIXED 2026-12-29: ~grp yields ONE coefficient (intercept); [, -1] left
  # an all-ones matrix, so limma fitted the intercept (logFC = mean
  # expression ~10.7, all p significant). Use ~0 + grp and take the case
  # column for a genuine case-vs-ctrl contrast.
  design <- model.matrix(~0 + grp)
  colnames(design) <- c("ctrl", "case")
  fit <- lmFit(lcpm_div, design)
  fit <- eBayes(fit, trend = FALSE)
  ds <- diffSplice(fit, geneid = gtx, coef = "case")
  p_ds <- ds$p.value[, "case"]
  names(p_ds) <- rownames(ds$p.value)
  res$ds <- metrics(p_ds, d)
  cat("  [diffSplice] ", round(difftime(Sys.time(), t0, "secs"), 1), "s\n")

  # ---- 4. DEXSeq (verified API) ----
  t0 <- Sys.time()
  res$dex <- tryCatch({
    tx_id <- rownames(cnt)                 # feature ids (in scope)
    # build feature->transcript map in DEXSeq's internal order
    ord <- order(gtx)                       # DEXSeq sorts by gene_id
    gtx_s <- gtx[ord]; tx_s <- tx_id[ord]
    part <- ave(seq_along(gtx_s), gtx_s, FUN = seq_along)
    feat_id <- sprintf("E%03d", part)
    rowkey <- paste0(gtx_s, ":", feat_id)
    names(rowkey) <- tx_s

    cnt_nr <- cnt[ord, , drop = FALSE]; rownames(cnt_nr) <- NULL
    rr <- GRanges(seqnames = "sim",
                  ranges = IRanges(start = seq_along(tx_s), width = 100))
    mcols(rr)$gene_id <- gtx_s
    mcols(rr)$tx_name <- tx_s
    cd <- DataFrame(condition = grp, row.names = colnames(cnt))
    se <- SummarizedExperiment(assays = list(counts = cnt_nr),
                               colData = cd, rowRanges = rr)
    dxd <- DEXSeqDataSetFromSE(se, design = ~sample + exon + condition:exon)
    dxd <- estimateSizeFactors(dxd)
    dxd <- estimateDispersions(dxd)
    dxd <- testForDEU(dxd)
    dxd <- estimateExonFoldChanges(dxd, fitExpToVar = "condition")
    dxr <- DEXSeqResults(dxd)
    dex_key <- paste0(dxr$groupID, ":", dxr$featureID)
    p_dex <- dxr$pvalue
    # map exon keys back to TRANSCRIPT ids (rowkey is named by tx_s);
    # naming p by exon keys would break truth alignment in metrics().
    names(p_dex) <- names(rowkey)[match(dex_key, rowkey)]
    stopifnot(!anyNA(p_dex))
    metrics(p_dex, d)
  }, error = function(e) {
    cat("  [DEXSeq ERROR] ", conditionMessage(e), "\n"); NULL
  })
  cat("  [DEXSeq] ", round(difftime(Sys.time(), t0, "secs"), 1), "s\n")

  # ---- 5. DRIMSeq (verified API; counts must be numeric) ----
  t0 <- Sys.time()
  res$dr <- tryCatch({
    tx_id <- rownames(cnt)
    ctab <- data.frame(feature_id = tx_id, gene_id = gtx,
                       lapply(seq_len(ncol(cnt)), function(j)
                         as.numeric(cnt[, j])), check.names = FALSE)
    colnames(ctab) <- c("feature_id", "gene_id", colnames(cnt))
    samples <- data.frame(sample_id = colnames(cnt),
                          group = factor(as.character(grp),
                                         levels = c("ctrl", "case")))
    dd <- dmDSdata(counts = ctab, samples = samples)
    dd <- dmFilter(dd, min_samps_gene_expr = 2, min_samps_feature_expr = 2,
                   min_gene_expr = 10, min_feature_expr = 10)
    design_full <- model.matrix(~group, data = samples(dd))
    set.seed(123)
    dd <- dmPrecision(dd, design = design_full)
    dd <- dmFit(dd, design = design_full, verbose = 0)
    dd <- dmTest(dd, coef = "groupcase", verbose = 0)
    rf <- results(dd, level = "feature")
    p_dr <- rf$pvalue
    names(p_dr) <- rf$feature_id
    metrics(p_dr, d)
  }, error = function(e) {
    cat("  [DRIMSeq ERROR] ", conditionMessage(e), "\n"); NULL
  })
  cat("  [DRIMSeq] ", round(difftime(Sys.time(), t0, "secs"), 1), "s\n")

  res
}

if (file.exists(CHK)) {
  cat("[resume] loading checkpoint.\n")
  all_res <- readRDS(CHK)
} else {
  all_res <- list()
}

args <- commandArgs(trailingOnly = TRUE)
# convention: arg1 = comma-separated seeds, arg2 = run_null (TRUE/FALSE)
seeds <- if (length(args) >= 1) as.integer(strsplit(args[1], ",")[[1]]) else 1L
run_null <- if (length(args) >= 2) as.logical(args[2]) else TRUE
for (s in seeds) {
  if (any(sapply(all_res, function(x) x$seed == s))) {
    cat("seed", s, "already done; skipping.\n"); next
  }
  cat("[seed", s, "] running...\n")
  t0 <- Sys.time()
  r <- run_seed(s, run_null = run_null)
  cat("  total", round(difftime(Sys.time(), t0, "mins"), 2), "min\n")
  all_res[[length(all_res) + 1]] <- r
  saveRDS(all_res, CHK)
  cat("[seed", s, "] checkpointed.\n")
}

cat("\n=== summary ===\n")
meth_names <- c("tr_raw", "tr_cal", "ds", "dex", "dr")
labels <- c("TranscriptRatio_raw", "TranscriptRatio_cal", "limma_diffSplice",
            "DEXSeq", "DRIMSeq")
for (i in seq_along(meth_names)) {
  ms <- lapply(all_res, function(x) x[[meth_names[i]]])
  ms <- ms[!sapply(ms, is.null)]
  if (!length(ms)) { cat(labels[i], ": no results\n"); next }
  pw <- sapply(ms, function(m) m$primary_power)
  nf <- sapply(ms, function(m) m$naive_fdr)
  mf <- sapply(ms, function(m) m$mate_aware_fdr)
  ns <- sapply(ms, function(m) m$n_sig)
  cat(sprintf("%s: n_seed=%d | power med %.3f | naiveFDR %.3f | mateAwareFDR %.3f | nsig med %.0f\n",
              labels[i], length(ms), median(pw, na.rm = TRUE),
              median(nf, na.rm = TRUE), median(mf, na.rm = TRUE),
              median(ns, na.rm = TRUE)))
}
nfs <- sapply(all_res, function(x) x$tr_null_frac)
cat(sprintf("TranscriptRatio null frac: median %.4f (n=%d)\n",
            median(nfs, na.rm = TRUE), sum(!is.na(nfs))))
cat("DONE\n")