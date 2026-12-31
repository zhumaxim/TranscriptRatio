# Plan G improvements: (1) null uniformity for diffSplice/DEXSeq/DRIMSeq
# on pure-null simulations (shift_frac=0); (2) real quasi-Poisson
# dispersion for diffSplice instead of rowVars(logCPM) proxy.
#
# Outputs:
#   planG_null_uniform.tsv  - null frac per method per seed (5 seeds)
#   planG_ds_realod.rds     - diffSplice with real dispersion, 5 seeds
#   tmp_planG_improve_out.txt - summary log

suppressPackageStartupMessages({
  library(limma); library(edgeR); library(matrixStats)
  library(DEXSeq); library(DRIMSeq); library(SummarizedExperiment)
  library(GenomicRanges)
})
source("D:/maxim/TranscriptRatio/R/ratios.R")

OUT <- "D:/maxim/work/20261222/se_build"
log_file <- "C:/Users/zhuma/.openclaw/workspace/tmp_planG_improve_out.txt"
log_con <- file(log_file, "w")
log_msg <- function(...) writeLines(paste0(...), log_con)

# ---- verbatim sim_dataset from tmp_planG_h2h.R ----
# NOTE: this function uses R's built-in log(), so do NOT shadow it.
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

# ---- metrics (verbatim from tmp_planG_h2h.R) ----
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

# ---- Part 1: null uniformity (pure-null simulations, shift_frac=0) ----
log_msg("=== Part 1: null uniformity (shift_frac=0, 5 seeds) ===")
seeds_null <- 1:5
null_results <- data.frame()

# Pilot mode: if arg "pilot" passed, use G=10 for quick API verification
args <- commandArgs(trailingOnly = TRUE)
pilot_mode <- "pilot" %in% args
if (pilot_mode) {
  log_msg("PILOT MODE: G=10, n=20 for quick API verification")
  G_pilot <- 10; n_pilot <- 20
} else {
  G_pilot <- 2000; n_pilot <- 50
}

for (s in seeds_null) {
  log_msg("seed ", s, ": generating pure-null dataset...")
  t0 <- Sys.time()
  if (pilot_mode) {
    d <- sim_dataset(s, G = G_pilot, n = n_pilot, shift_frac = 0)
  } else {
    d <- sim_dataset(s, shift_frac = 0)  # NO shift -> all null
  }
  cnt <- d$cnt; gtx <- d$gene_of_tx; gidx <- d$gidx
  
  # --- diffSplice with real quasi-Poisson dispersion ---
  lcpm <- edgeR::cpm(cnt, log = TRUE, prior.count = 0.5)
  # Real dispersion: quasi-Poisson od = var/mean - 1, floored at 0
  mu <- rowMeans(cnt)
  var_cnt <- matrixStats::rowVars(cnt)
  od_real <- pmax(var_cnt / pmax(mu, 0.1) - 1, 0)
  div <- cnt / (1 + od_real)
  lcpm_div <- edgeR::cpm(div, log = TRUE, prior.count = 0.5)
  design <- model.matrix(~d$grp)
  fit <- eBayes(lmFit(lcpm_div, design,
                      genes = data.frame(GeneID = gtx,
                                         row.names = rownames(cnt))),
                trend = FALSE)
  case_col <- which(colnames(fit$coefficients) == "grpcase")
  if (!length(case_col)) case_col <- ncol(fit$coefficients)
  ds <- diffSplice(fit, geneid = gtx, coef = case_col)
  p_ds <- ds$p.value[, case_col]
  names(p_ds) <- rownames(ds$p.value)
  p_ds <- p_ds[is.finite(p_ds)]
  null_frac_ds <- mean(p_ds < 0.05)
  
  # --- DEXSeq (verified API from tmp_planG_dexpatch.R) ---
  tx_id <- rownames(cnt)
  ord <- order(gtx)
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
  cd <- DataFrame(condition = d$grp, row.names = colnames(cnt))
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
  names(p_dex) <- names(rowkey)[match(dex_key, rowkey)]   # tx ids, NOT exon keys
  p_dex <- p_dex[is.finite(p_dex)]
  null_frac_dex <- mean(p_dex < 0.05)
  
  # --- DRIMSeq (verified API from tmp_planG_h2h.R) ---
  tx_id <- rownames(cnt)
  ctab <- data.frame(feature_id = tx_id, gene_id = gtx,
                     lapply(seq_len(ncol(cnt)), function(j)
                       as.numeric(cnt[, j])), check.names = FALSE)
  colnames(ctab) <- c("feature_id", "gene_id", colnames(cnt))
  samples <- data.frame(sample_id = colnames(cnt),
                        group = factor(as.character(d$grp),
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
  p_dr <- p_dr[is.finite(p_dr)]
  null_frac_drim <- mean(p_dr < 0.05)
  
  # --- TranscriptRatio (split-half null, for reference) ---
  null_frac_tr <- NA_real_  # will fill from previous checkpoint
  
  elapsed <- difftime(Sys.time(), t0, "secs")
  log_msg("  done in ", round(elapsed, 1), "s")
  log_msg("  diffSplice null frac: ", sprintf("%.4f", null_frac_ds))
  log_msg("  DEXSeq null frac:     ", sprintf("%.4f", null_frac_dex))
  log_msg("  DRIMSeq null frac:    ", sprintf("%.4f", null_frac_drim))
  
  null_results <- rbind(null_results, data.frame(
    seed = s,
    diffSplice = null_frac_ds,
    DEXSeq = null_frac_dex,
    DRIMSeq = null_frac_drim,
    TranscriptRatio = null_frac_tr
  ))
}

log_msg("\n=== Null uniformity summary (median across 5 seeds) ===")
log_msg("diffSplice: ", sprintf("%.4f", median(null_results$diffSplice)),
    " [", sprintf("%.4f", min(null_results$diffSplice)), "-",
    sprintf("%.4f", max(null_results$diffSplice)), "]")
log_msg("DEXSeq:     ", sprintf("%.4f", median(null_results$DEXSeq)),
    " [", sprintf("%.4f", min(null_results$DEXSeq)), "-",
    sprintf("%.4f", max(null_results$DEXSeq)), "]")
log_msg("DRIMSeq:    ", sprintf("%.4f", median(null_results$DRIMSeq)),
    " [", sprintf("%.4f", min(null_results$DRIMSeq)), "-",
    sprintf("%.4f", max(null_results$DRIMSeq)), "]")

write.table(null_results, file.path(OUT, "planG_null_uniform.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
log_msg("\nSaved: planG_null_uniform.tsv")

# ---- Part 2: diffSplice with real dispersion on shift simulations ----
log_msg("\n=== Part 2: diffSplice with real quasi-Poisson dispersion (5 seeds) ===")
seeds_shift <- 1:5
ds_realod_results <- list()

for (s in seeds_shift) {
  log_msg("seed ", s, ": computing diffSplice with real dispersion...")
  t0 <- Sys.time()
  d <- sim_dataset(s, shift_frac = 0.10)  # WITH shift
  cnt <- d$cnt; gtx <- d$gene_of_tx
  
  lcpm <- edgeR::cpm(cnt, log = TRUE, prior.count = 0.5)
  mu <- rowMeans(cnt)
  var_cnt <- matrixStats::rowVars(cnt)
  od_real <- pmax(var_cnt / pmax(mu, 0.1) - 1, 0)
  div <- cnt / (1 + od_real)
  lcpm_div <- edgeR::cpm(div, log = TRUE, prior.count = 0.5)
  design <- model.matrix(~d$grp)
  fit <- eBayes(lmFit(lcpm_div, design,
                      genes = data.frame(GeneID = gtx,
                                         row.names = rownames(cnt))),
                trend = FALSE)
  case_col <- which(colnames(fit$coefficients) == "grpcase")
  if (!length(case_col)) case_col <- ncol(fit$coefficients)
  ds <- diffSplice(fit, geneid = gtx, coef = case_col)
  p_ds <- ds$p.value[, case_col]
  names(p_ds) <- rownames(ds$p.value)
  
  m <- metrics(p_ds, d)
  ds_realod_results[[s]] <- m
  elapsed <- difftime(Sys.time(), t0, "secs")
  log_msg("  done in ", round(elapsed, 1), "s; n_sig=", m$n_sig,
      " power=", sprintf("%.3f", m$primary_power),
      " mateFDR=", sprintf("%.3f", m$mate_aware_fdr))
}

log_msg("\n=== diffSplice real-dispersion summary (median across 5 seeds) ===")
pw <- sapply(ds_realod_results, function(m) m$primary_power)
nf <- sapply(ds_realod_results, function(m) m$naive_fdr)
mf <- sapply(ds_realod_results, function(m) m$mate_aware_fdr)
ns <- sapply(ds_realod_results, function(m) m$n_sig)
log_msg("power:    ", sprintf("%.3f", median(pw)),
    " [", sprintf("%.3f", min(pw)), "-", sprintf("%.3f", max(pw)), "]")
log_msg("naiveFDR: ", sprintf("%.3f", median(nf)))
log_msg("mateFDR:  ", sprintf("%.3f", median(mf)))
log_msg("nsig:     ", sprintf("%.0f", median(ns)))

saveRDS(ds_realod_results, file.path(OUT, "planG_ds_realod.rds"))
log_msg("\nSaved: planG_ds_realod.rds")
log_msg("\nIMPROVE DONE")
close(log_con)