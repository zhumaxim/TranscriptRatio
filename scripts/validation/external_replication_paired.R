# Work item D route 2: SRP432629 paired-model rerun.
# Observation arm uses ~ patient + tissue (patient blocking exploits the
# 123 paired patients); null arm keeps the tumor-internal split-half with
# ~ groups (identical protocol to planE/F and to the route-1 run, so the
# calibration-transferability claim stays strictly comparable).
# ratio_diff_test now accepts a `design` argument (verified by
# tmp_planD_paired_verify.R: default path bit-identical; paired design
# increases power; null path unaffected).
# Outputs (D:/maxim/work/20261229/se_build):
#   planD_paired_arm.rds, planD_paired_summary.tsv,
#   planD_paired_per_tx.tsv.gz, planD_paired_vs_unpaired.tsv
suppressPackageStartupMessages({
  library(data.table); library(matrixStats); library(GenomicFeatures)
})
source("D:/maxim/TranscriptRatio/R/ratios.R")
source("D:/maxim/TranscriptRatio/R/calibrate_null.R")

OUT <- "D:/maxim/work/20261229/se_build"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
QUANT_ROOT <- "D:/maxim/work/20261229/SRP432629/salmon_quant"
SEED <- 20261226L
CHK <- file.path(OUT, "planD_paired_arm.rds")

if (file.exists(CHK)) {
  cat("[resume] checkpoint found; loading.\n")
  arm <- readRDS(CHK)
  goto_metrics <- TRUE
} else {
  goto_metrics <- FALSE
}

if (!goto_metrics) {
cat("[1] sample order + grouping + patient (SraRunTable)...\n")
st <- fread("D:/maxim/work/20261229/SRP432629/SraRunTable.csv")
st[, condition := factor(ifelse(source_name == "Tumor", "tumor", "normal"),
                         levels = c("normal", "tumor"))]
runs <- st$Run
grp <- st$condition
patient <- st$patient
tumor_idx <- which(grp == "tumor")
cat("   n =", length(runs), "| tumor:", length(tumor_idx),
    "| normal:", sum(grp == "normal"),
    "| patients:", length(unique(patient)), "\n")
stopifnot(length(unique(patient)) == length(runs) / 2L)
stopifnot(all(runs %in% list.files(QUANT_ROOT)))

cat("[2] TxDb gene mapping (GENCODE v36, same as planE/F/D)...\n")
db <- loadDb("D:/maxim/work/REF/txdb_gencode_v36_db")
tg <- transcriptsBy(db, "gene")
tx_name <- as.character(mcols(transcripts(db))$tx_name)
gene_of_tx <- rep(NA_character_, length(tx_name)); names(gene_of_tx) <- tx_name
for (g in names(tg)) {
  tt <- mcols(tg[[g]])$tx_name
  if (length(tt)) gene_of_tx[as.character(tt)] <- g
}

cat("[3] canonical transcript universe...\n")
q1 <- fread(file.path(QUANT_ROOT, runs[1], "quant.sf"),
            select = c("Name", "EffectiveLength", "NumReads"))
canon <- trimws(q1$Name)
cat("   canonical tx:", length(canon), "\n")

cat("[4] build counts/length matrices from quant.sf...\n")
t0 <- Sys.time()
cnt <- matrix(0, nrow = length(canon), ncol = length(runs),
              dimnames = list(canon, runs))
len <- cnt
for (i in seq_along(runs)) {
  q <- fread(file.path(QUANT_ROOT, runs[i], "quant.sf"),
             select = c("Name", "EffectiveLength", "NumReads"))
  stopifnot(identical(trimws(q$Name), canon))
  cnt[, i] <- q$NumReads
  len[, i] <- q$EffectiveLength
  if (i %% 40 == 0) cat("   ", i, "/", length(runs), "\n")
}
tpm_raw <- cnt / len
tpm <- sweep(tpm_raw, 2, colSums(tpm_raw), "/") * 1e6
cat("   elapsed", round(difftime(Sys.time(), t0, "mins"), 1), "min\n")

cat("[5] expression filters + multi-isoform gene blocks...\n")
g_all <- gene_of_tx[canon]
keep <- rowSums(cnt >= 1) >= 5 & !is.na(g_all)
cat("   expressed tx:", sum(keep), "\n")
g_sub_all <- factor(g_all[match(canon[keep], canon)])
gtab <- table(g_sub_all); multi <- names(gtab)[gtab > 1]
common_multi <- canon[keep][g_sub_all %in% multi]
g_sub <- factor(g_all[match(common_multi, canon)])
cat("   multi-isoform set:", length(common_multi), "tx,",
    nlevels(g_sub), "genes\n")
mat <- tpm[common_multi, , drop = FALSE]
rm(tpm_raw, tpm, cnt, len); invisible(gc())

cat("[6] paired observed contrast (~ patient + tissue)...\n")
t0 <- Sys.time()
groups_obs <- factor(as.character(grp), levels = c("normal", "tumor"))
patient_f <- factor(as.character(patient))
d_paired <- stats::model.matrix(~ patient_f + groups_obs)
colnames(d_paired)[ncol(d_paired)] <- "GroupB"   # tested coefficient
cat("   design:", ncol(d_paired), "cols |",
    paste(colnames(d_paired)[1:3], collapse = ", "), "... |",
    colnames(d_paired)[ncol(d_paired)], "\n")
res <- ratio_diff_test(mat, groups_obs, gene_of_tx = g_sub, trend = FALSE,
                       design = d_paired)
p_obs <- res$P.Value
cat("   n =", length(p_obs), "| NA p =", sum(is.na(p_obs)),
    "| p<0.05 =", sum(p_obs < 0.05, na.rm = TRUE),
    "| elapsed", round(difftime(Sys.time(), t0, "mins"), 1), "min\n")
fdr_raw <- p.adjust(p_obs, "BH")
saveRDS(list(res = res, p_obs = p_obs, fdr_raw = fdr_raw,
             mat_dim = dim(mat), tumor_idx = tumor_idx, runs = runs,
             grp = as.character(grp), patient = as.character(patient),
             g_sub_levels = levels(g_sub), common_multi = common_multi),
        file.path(OUT, "planD_paired_observed.rds"))
cat("[6b] paired observed arm checkpointed.\n")

cat("[7] split-half empirical null (nsplit=3, seed", SEED,
    ", ~ groups null -- unchanged protocol)...\n")
t0 <- Sys.time()
make_run <- function(ia, ib) {
  g2 <- factor(rep(c("A", "B"), c(length(ia), length(ib))),
               levels = c("A", "B"))
  r <- ratio_diff_test(mat[, c(ia, ib), drop = FALSE], g2,
                       gene_of_tx = g_sub, trend = FALSE)
  r$P.Value
}
p_null <- split_half_null(tumor_idx, nsplit = 3L, fun = make_run,
                          seed = SEED)
frac <- null_uniformity(p_null)
verdict <- if (is.finite(frac) && frac > 0.06) "inflated" else "calibrated"
cat("   null n =", length(p_null), "| median =",
    round(median(p_null), 4), "| frac<0.05 =", round(frac, 4),
    "| verdict:", verdict,
    "| elapsed", round(difftime(Sys.time(), t0, "mins"), 1), "min\n")
saveRDS(list(p_null = p_null, frac = frac, verdict = verdict,
             tumor_idx = tumor_idx),
        file.path(OUT, "planD_paired_null.rds"))
cat("[7b] null arm checkpointed.\n")

cat("[8] calibration + full-arm checkpoint...\n")
cal <- calibrate_null(p_obs, p_null)
sig_cal <- !is.na(cal$fdr) & cal$fdr < 0.05
sig_raw <- !is.na(fdr_raw) & fdr_raw < 0.05
arm <- list(name = "SRP432629_paired", res = res, p_obs = p_obs,
            p_null = p_null, frac = frac, verdict = verdict,
            fdr_raw = fdr_raw, cal = cal, sig_cal = sig_cal,
            sig_raw = sig_raw, n_raw_tx = sum(sig_raw),
            n_cal_tx = sum(sig_cal),
            genes_raw = unique(res$gene[sig_raw]),
            genes_cal = unique(res$gene[sig_cal]),
            n_tx = nrow(mat), n_genes = nlevels(g_sub),
            runs = runs, grp = as.character(grp),
            patient = as.character(patient), tumor_idx = tumor_idx)
saveRDS(arm, CHK)
cat("[8b] full paired arm checkpointed.\n")
}

cat("[9] summary metrics...\n")
tx <- arm$res$transcript
cat("   n_tx:", arm$n_tx, "| n_genes:", arm$n_genes, "\n")
cat("   null median p:", round(median(arm$p_null), 4),
    "| frac<0.05:", round(arm$frac, 4), "| verdict:", arm$verdict, "\n")
cat("   observed p<0.05:", sum(arm$p_obs < 0.05, na.rm = TRUE),
    "(", round(100 * sum(arm$p_obs < 0.05, na.rm = TRUE) /
              sum(!is.na(arm$p_obs)), 1), "% )\n")
cat("   raw BH sig tx:", arm$n_raw_tx, "| genes:",
    length(arm$genes_raw), "\n")
cat("   cal BH sig tx:", arm$n_cal_tx, "| genes:",
    length(arm$genes_cal), "\n")
cat("   cal increment tx:",
    round(100 * (arm$n_cal_tx - arm$n_raw_tx) / arm$n_raw_tx, 1), "%\n")
cat("   genes with >=1 cal DTU tx:",
    round(100 * length(arm$genes_cal) / arm$n_genes, 1), "%\n")

dt <- data.table(transcript = tx, gene = arm$res$gene,
                 logFC = as.numeric(arm$res$logFC),
                 AmeanCLR = arm$res$AmeanCLR,
                 p_raw = arm$p_obs, fdr_raw = arm$fdr_raw,
                 fdr_cal = arm$cal$fdr,
                 sig_raw = arm$sig_raw, sig_cal = arm$sig_cal)
fwrite(dt, file.path(OUT, "planD_paired_per_tx.tsv.gz"))
cat("[10] per-tx table written.\n")

sm <- data.table(
  metric = c("dataset", "model", "n_samples", "n_tumor", "n_normal",
             "n_patients", "n_tx", "n_genes", "null_n", "null_median_p",
             "null_frac_below_005", "null_verdict",
             "observed_p_below_005_pct", "raw_bh_sig_tx",
             "raw_bh_sig_genes", "cal_bh_sig_tx", "cal_bh_sig_genes",
             "cal_incr_tx_pct", "genes_with_cal_dtu_pct"),
  value = c("SRP432629", "~ patient + tissue", length(arm$runs),
            length(arm$tumor_idx), sum(arm$grp == "normal"),
            length(unique(arm$patient)), arm$n_tx, arm$n_genes,
            length(arm$p_null), round(median(arm$p_null), 4),
            round(arm$frac, 4), arm$verdict,
            round(100 * sum(arm$p_obs < 0.05, na.rm = TRUE) /
                  sum(!is.na(arm$p_obs)), 1),
            arm$n_raw_tx, length(arm$genes_raw), arm$n_cal_tx,
            length(arm$genes_cal),
            round(100 * (arm$n_cal_tx - arm$n_raw_tx) / arm$n_raw_tx, 1),
            round(100 * length(arm$genes_cal) / arm$n_genes, 1)))
fwrite(sm, file.path(OUT, "planD_paired_summary.tsv"))
cat("[11] summary written.\nDONE\n")