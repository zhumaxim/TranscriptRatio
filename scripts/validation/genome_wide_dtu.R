# Plan-C work item E: genome-wide compositional DTU analysis on the
# full multi-isoform gene set of SRP229747, with split-half empirical
# null calibration. Follows METHODS_VALIDATION_REPORT.md conventions:
#   - trend = FALSE (avoids the var.prior edge case, report section 8.3)
#   - FDR aggregation = global pooled BH for the calibration layer
#   - null = within-tumour split-half, nsplit = 3, seed 20261226
# Outputs:
#   planE_full_clr_null.tsv    - summary diagnostics
#   planE_full_dtu_results.tsv.gz - per-transcript observed results +
#                                  calibrated p/FDR
#   planE_full_dtu.rds         - full objects for later re-analysis
suppressPackageStartupMessages({
  library(SummarizedExperiment); library(limma); library(data.table)
  library(matrixStats); library(GenomicFeatures)
})
source("D:/maxim/TranscriptRatio/R/ratios.R")
source("D:/maxim/TranscriptRatio/R/calibrate_null.R")

OUT <- "D:/maxim/work/20261222/se_build"

cat("[1] loading SE...\n")
se <- readRDS(file.path(OUT, "se_full.rds"))
cnt <- assay(se, "counts"); len <- assay(se, "length")
grp <- factor(colData(se)$condition, levels = c("normal", "tumor"))
tumor_idx <- which(grp == "tumor"); normal_idx <- which(grp == "normal")
cat("   n tumor:", length(tumor_idx), " n normal:", length(normal_idx), "\n")

cat("[2] TPM + tx2gene...\n")
tpm_raw <- cnt / len
tpm <- sweep(tpm_raw, 2, colSums(tpm_raw), "/") * 1e6

db <- loadDb("D:/maxim/work/REF/txdb_gencode_v36_db")
tg <- transcriptsBy(db, "gene")
tx_name <- as.character(mcols(transcripts(db))$tx_name)
gene_of_tx <- rep(NA_character_, length(tx_name)); names(gene_of_tx) <- tx_name
for (g in names(tg)) {
  tt <- mcols(tg[[g]])$tx_name
  if (length(tt)) gene_of_tx[as.character(tt)] <- g
}

g_all <- gene_of_tx[rownames(cnt)]
keep <- rowSums(cnt >= 1) >= 5 & !is.na(g_all)
cnt_k <- cnt[keep, ]; tpm_k <- tpm[keep, ]; g_k <- g_all[keep]
gtab <- table(g_k); multi <- names(gtab)[gtab > 1]
keep2 <- g_k %in% multi
mat <- tpm_k[keep2, ]
g_subv <- factor(g_k[keep2])
cat("   genome-wide set:", nrow(mat), "tx,", nlevels(g_subv), "genes\n")
cat("   isoforms per gene: median",
    median(as.integer(table(g_subv))), " range",
    min(table(g_subv)), "-", max(table(g_subv)), "\n")
rm(tpm_raw, tpm, cnt_k, tpm_k); invisible(gc())

# wrapper honouring split_half_null's fun(idx_a, idx_b) contract
run_clr <- function(ia, ib) {
  groups <- factor(rep(c("A", "B"), c(length(ia), length(ib))),
                   levels = c("A", "B"))
  res <- ratio_diff_test(mat[, c(ia, ib), drop = FALSE], groups,
                         gene_of_tx = g_subv, trend = FALSE)
  res$P.Value
}

cat("[3] observed tumor-vs-normal CLR test (trend=FALSE)...\n")
t0 <- Sys.time()
groups_obs <- factor(as.character(grp), levels = c("normal", "tumor"))
res_obs <- ratio_diff_test(mat, groups_obs, gene_of_tx = g_subv,
                           trend = FALSE)
p_obs <- res_obs$P.Value
n_na <- sum(is.na(p_obs))
cat("   observed: n =", length(p_obs), " NA p =", n_na,
    " p<0.05 =", sum(p_obs < 0.05, na.rm = TRUE),
    " elapsed", round(difftime(Sys.time(), t0, "mins"), 1), "min\n")
fdr_raw_global <- p.adjust(p_obs, "BH")
n_raw_global <- sum(fdr_raw_global < 0.05, na.rm = TRUE)
cat("   raw global BH sig:", n_raw_global, "\n")

cat("[4] split-half null over tumours (3 splits, seed 20261226)...\n")
t0 <- Sys.time()
p_null <- split_half_null(tumor_idx, nsplit = 3L, fun = run_clr,
                          seed = 20261226L)
frac <- null_uniformity(p_null)
verdict <- if (is.finite(frac) && frac > 0.06) "inflated" else "calibrated"
cat("   null: n =", length(p_null),
    " median =", round(median(p_null), 4),
    " frac<0.05 =", round(frac, 4), " verdict:", verdict,
    " elapsed", round(difftime(Sys.time(), t0, "mins"), 1), "min\n")

cat("[5] calibration (global pooled BH)...\n")
cal <- calibrate_null(p_obs, p_null)
n_cal <- sum(!is.na(cal$fdr) & cal$fdr < 0.05)
cat("   calibrated sig (global BH @5%):", n_cal, "\n")

# gene-level summaries
sig_cal <- !is.na(cal$fdr) & cal$fdr < 0.05
sig_raw <- fdr_raw_global < 0.05
genes_cal <- unique(res_obs$gene[sig_cal])
genes_raw <- unique(res_obs$gene[sig_raw])
cat("   DTU genes (>=1 tx cal FDR<0.05):", length(genes_cal),
    " vs raw:", length(genes_raw), "\n")

# per-transcript results table
res_out <- data.table(
  transcript = res_obs$transcript,
  gene = res_obs$gene,
  logFC = res_obs$logFC,
  AmeanCLR = res_obs$AmeanCLR,
  P.Value = res_obs$P.Value,
  adj.P.Val.gene = res_obs$adj.P.Val,
  p_cal = cal$p_cal,
  fdr_cal_global = cal$fdr,
  fdr_raw_global = fdr_raw_global,
  sig_cal = sig_cal,
  sig_raw = sig_raw
)
fwrite(res_out, file.path(OUT, "planE_full_dtu_results.tsv.gz"),
       sep = "\t")

fwrite(data.frame(
  stage = c("observed", "null", "calibrated"),
  n = c(length(p_obs), length(p_null), NA),
  frac_below_005 = c(mean(p_obs < 0.05, na.rm = TRUE), frac, NA),
  median_p = c(median(p_obs, na.rm = TRUE), median(p_null), NA),
  sig_global_BH = c(n_raw_global, NA, n_cal),
  dtu_genes = c(length(genes_raw), NA, length(genes_cal)),
  verdict = c(NA, verdict, NA)
), file.path(OUT, "planE_full_clr_null.tsv"), sep = "\t")

saveRDS(list(p_obs = p_obs, p_null = p_null, cal = cal,
             frac = frac, verdict = verdict,
             n_raw_global = n_raw_global, n_cal = n_cal,
             genes_cal = genes_cal, genes_raw = genes_raw,
             res_obs = res_obs),
        file.path(OUT, "planE_full_dtu.rds"))
cat("[done]\n")