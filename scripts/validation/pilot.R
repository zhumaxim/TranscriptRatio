# Plan-C feasibility pilot (work item A + item 1):
# Does the split-half empirical null calibrate the TranscriptRatio
# CLR + moderated-t pipeline itself?
#
# Design:
#  - TPM from counts/effective-length, multi-isoform genes, seeded
#    3,000-gene subset (speed; the diagnostic is a rate estimate).
#  - Observed contrast: tumor (51) vs normal (49), ratio_diff_test as-is.
#  - Null: split_half_null over the 51 tumours, 3 splits, wrapping
#    ratio_diff_test through the fun(idx_a, idx_b) contract.
#  - Report null-uniformity, verdict, calibrated significance.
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
cat("   multi-isoform tx:", sum(keep2), " genes:", length(multi), "\n")

set.seed(20261226)
g_sub <- sample(multi, 3000)
tx_sub <- which(g_k %in% g_sub)
mat <- tpm_k[tx_sub, ]
g_subv <- factor(g_k[tx_sub])
cat("   pilot subset:", length(tx_sub), "tx,", nlevels(g_subv), "genes\n")

# wrapper honouring split_half_null's fun(idx_a, idx_b) contract
run_clr <- function(ia, ib) {
  groups <- factor(rep(c("A", "B"), c(length(ia), length(ib))),
                   levels = c("A", "B"))
  res <- ratio_diff_test(mat[, c(ia, ib), drop = FALSE], groups,
                         gene_of_tx = g_subv)
  res$P.Value
}

cat("[3] observed tumor-vs-normal CLR test...\n")
groups_obs <- factor(as.character(grp), levels = c("normal", "tumor"))
res_obs <- ratio_diff_test(mat, groups_obs, gene_of_tx = g_subv)
p_obs <- res_obs$P.Value
cat("   observed: n =", length(p_obs),
    " p<0.05 =", sum(p_obs < 0.05), "\n")
cat("   note: ratio_diff_test BH is per-gene-block; global BH computed below\n")
n_raw_global <- sum(p.adjust(p_obs, "BH") < 0.05)

cat("[4] split-half null over tumours (3 splits)...\n")
p_null <- split_half_null(tumor_idx, nsplit = 3L, fun = run_clr,
                          seed = 20261226L)
frac <- null_uniformity(p_null)
verdict <- if (is.finite(frac) && frac > 0.06) "inflated" else "calibrated"
cat("   null: n =", length(p_null),
    " median =", round(median(p_null), 4),
    " frac<0.05 =", round(frac, 4), " verdict:", verdict, "\n")

cat("[5] calibration...\n")
cal <- calibrate_null(p_obs, p_null)
n_cal <- sum(!is.na(cal$fdr) & cal$fdr < 0.05)
cat("   calibrated sig (global BH @5%):", n_cal,
    " vs raw global BH:", n_raw_global, "\n")

fwrite(data.frame(
  stage = c("observed", "null", "calibrated"),
  n = c(length(p_obs), length(p_null), NA),
  frac_below_005 = c(mean(p_obs < 0.05), frac, NA),
  median_p = c(median(p_obs), median(p_null), NA),
  sig_global_BH = c(n_raw_global, NA, n_cal),
  verdict = c(NA, verdict, NA)
), file.path(OUT, "planC_audit_clr_null.tsv"), sep = "\t")
saveRDS(list(p_obs = p_obs, p_null = p_null, cal = cal,
             frac = frac, verdict = verdict,
             n_raw_global = n_raw_global, n_cal = n_cal),
        file.path(OUT, "planC_audit_clr_null.rds"))
cat("[done]\n")