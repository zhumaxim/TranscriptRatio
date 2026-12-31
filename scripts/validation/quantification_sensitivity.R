# Quantification-method sensitivity analysis: Salmon (primary) vs RSEM
# (D:/maxim/work/20261222/rsem_quant_133) on SRP229747.
# Controlled conditions (per analysis plan):
#   1. same 100 samples, same tumour/normal grouping (SraRunTable order)
#   2. same transcript annotation (GENCODE v36 TxDb gene mapping)
#   3. common transcript universe = transcripts passing the expression
#      filter in BOTH arms; gene blocks rebuilt on that universe
#   4. identical pseudocount/CLR/limma(trend=FALSE)/empirical-null design
#      (ratio_diff_test + split_half_null, nsplit=3, seed 20261226)
#   5. identical split-half partitions (split_half_null is set.seed-d
#      eterministic; same tumor_idx order => same permutations)
#   6. TPMs never mixed across quantifiers; RSEM TPM fed to TranscriptRatio
#      exactly as Salmon TPM is.
# Salmon TPM rebuilt from quant.sf (Name/EffectiveLength/NumReads) to avoid
# loading the 2.78GB SE with 20 infRep arrays (not needed here).
# Metrics: null uniformity; raw vs calibrated BH discoveries; significant
# transcript overlap; CLR effect-size correlation; gene-level detection
# overlap.
# Outputs (D:/maxim/work/20261222/se_build):
#   rsem_sens_summary.tsv, rsem_sens_per_tx.tsv.gz, rsem_sens.rds
suppressPackageStartupMessages({
  library(data.table); library(matrixStats); library(GenomicFeatures)
})
source("D:/maxim/TranscriptRatio/R/ratios.R")
source("D:/maxim/TranscriptRatio/R/calibrate_null.R")

OUT <- "D:/maxim/work/20261222/se_build"
RSEM_ROOT <- "D:/maxim/work/20261222/rsem_quant_133"
SALMON_ROOT <- "D:/maxim/work/20261222/salmon_quant"
SEED <- 20261226L

# Resume support: arm results are checkpointed; if both exist, only metrics
# are recomputed from the saved arms.
have_s <- file.exists(file.path(OUT, "rsem_sens_arm_salmon.rds"))
have_r <- file.exists(file.path(OUT, "rsem_sens_arm_rsem.rds"))
if (have_s && have_r) {
  cat("[resume] both arm RDS found; recomputing metrics only.\n")
  arm_s <- readRDS(file.path(OUT, "rsem_sens_arm_salmon.rds"))
  arm_r <- readRDS(file.path(OUT, "rsem_sens_arm_rsem.rds"))
  g_sub <- arm_s$res$gene
  tx <- arm_s$res$transcript
  goto_metrics <- TRUE
} else {
  goto_metrics <- FALSE
}

if (!goto_metrics) {
cat("[1] sample order + grouping (SraRunTable)...\n")
st <- fread("D:/maxim/work/SRP229747/SraRunTable.txt")
st[, condition := factor(ifelse(source_name == "LUAD", "tumor", "normal"),
                         levels = c("normal", "tumor"))]
runs <- st$Run
grp <- st$condition
tumor_idx <- which(grp == "tumor")
cat("   n =", length(runs), "| tumor:", length(tumor_idx),
    "| normal:", sum(grp == "normal"), "\n")

cat("[2] TxDb gene mapping (GENCODE v36, same as planE)...\n")
db <- loadDb("D:/maxim/work/REF/txdb_gencode_v36_db")
tg <- transcriptsBy(db, "gene")
tx_name <- as.character(mcols(transcripts(db))$tx_name)
gene_of_tx <- rep(NA_character_, length(tx_name)); names(gene_of_tx) <- tx_name
for (g in names(tg)) {
  tt <- mcols(tg[[g]])$tx_name
  if (length(tt)) gene_of_tx[as.character(tt)] <- g
}

cat("[3] Salmon canonical transcript universe (from quant.sf order)...\n")
q1 <- fread(file.path(SALMON_ROOT, runs[1], "quant.sf"),
            select = c("Name", "EffectiveLength", "NumReads"))
canon <- trimws(q1$Name)
cat("   canonical tx:", length(canon), "\n")

cat("[4] build Salmon counts/length matrices from quant.sf...\n")
t0 <- Sys.time()
cnt_s <- matrix(0, nrow = length(canon), ncol = length(runs),
                dimnames = list(canon, runs))
len_s <- cnt_s
for (i in seq_along(runs)) {
  q <- fread(file.path(SALMON_ROOT, runs[i], "quant.sf"),
             select = c("Name", "EffectiveLength", "NumReads"))
  stopifnot(identical(trimws(q$Name), canon))
  cnt_s[, i] <- q$NumReads
  len_s[, i] <- q$EffectiveLength
}
tpm_s_raw <- cnt_s / len_s
tpm_s <- sweep(tpm_s_raw, 2, colSums(tpm_s_raw), "/") * 1e6
cat("   elapsed", round(difftime(Sys.time(), t0, "mins"), 1), "min\n")

cat("[5] build RSEM TPM + expected_count matrices (rows = canon order)...\n")
t0 <- Sys.time()
tpm_r <- matrix(NA_real_, nrow = length(canon), ncol = length(runs),
                dimnames = list(canon, runs))
exp_r <- tpm_r
n_rsem_only <- 0L
for (i in seq_along(runs)) {
  f <- file.path(RSEM_ROOT, runs[i], paste0(runs[i], ".isoforms.results"))
  d <- fread(f, select = c("transcript_id", "expected_count", "TPM"))
  m <- match(d$transcript_id, canon)
  okm <- !is.na(m)                 # drop RSEM-only transcripts (not in common universe)
  n_rsem_only <- n_rsem_only + sum(!okm)
  tpm_r[m[okm], i] <- d$TPM[okm]
  exp_r[m[okm], i] <- d$expected_count[okm]
  if (i %% 20 == 0) cat("   ", i, "/", length(runs), "\n")
}
cat("   RSEM-only tx dropped (per-sample, summed):", n_rsem_only, "\n")
stopifnot(!any(is.na(tpm_r)), !any(is.na(exp_r)))
cat("   elapsed", round(difftime(Sys.time(), t0, "mins"), 1), "min\n")

cat("[6] expression filters + common universe...\n")
g_all <- gene_of_tx[canon]
keep_s <- rowSums(cnt_s >= 1) >= 5 & !is.na(g_all)
keep_r <- rowSums(exp_r >= 1) >= 5 & !is.na(g_all)
common <- canon[keep_s & keep_r]
cat("   salmon-pass:", sum(keep_s), "| rsem-pass:", sum(keep_r),
    "| common:", length(common), "\n")
g_sub_all <- factor(g_all[match(common, canon)])
gtab <- table(g_sub_all); multi <- names(gtab)[gtab > 1]
common_multi <- common[g_sub_all %in% multi]
g_sub <- factor(g_all[match(common_multi, canon)])
cat("   multi-isoform common set:", length(common_multi), "tx,",
    nlevels(g_sub), "genes\n")
cat("   isoforms per gene: median", median(as.integer(table(g_sub))),
    " range", min(table(g_sub)), "-", max(table(g_sub)), "\n")
mat_s <- tpm_s[common_multi, , drop = FALSE]
mat_r <- tpm_r[common_multi, , drop = FALSE]
rm(tpm_s_raw, tpm_s, tpm_r, exp_r, cnt_s, len_s); invisible(gc())

# identical wrapper for both arms (fun(idx_a, idx_b) contract)
make_run <- function(mat) {
  function(ia, ib) {
    groups <- factor(rep(c("A", "B"), c(length(ia), length(ib))),
                     levels = c("A", "B"))
    res <- ratio_diff_test(mat[, c(ia, ib), drop = FALSE], groups,
                           gene_of_tx = g_sub, trend = FALSE)
    res$P.Value
  }
}

run_arm <- function(name, mat) {
  cat("[arm:", name, "] observed tumor-vs-normal...\n")
  t0 <- Sys.time()
  groups_obs <- factor(as.character(grp), levels = c("normal", "tumor"))
  res <- ratio_diff_test(mat, groups_obs, gene_of_tx = g_sub, trend = FALSE)
  p_obs <- res$P.Value
  cat("   n =", length(p_obs), "| NA p =", sum(is.na(p_obs)),
      "| p<0.05 =", sum(p_obs < 0.05, na.rm = TRUE),
      "| elapsed", round(difftime(Sys.time(), t0, "mins"), 1), "min\n")
  fdr_raw <- p.adjust(p_obs, "BH")

  cat("[arm:", name, "] split-half null (nsplit=3, seed", SEED, ")...\n")
  t0 <- Sys.time()
  p_null <- split_half_null(tumor_idx, nsplit = 3L, fun = make_run(mat),
                            seed = SEED)
  frac <- null_uniformity(p_null)
  verdict <- if (is.finite(frac) && frac > 0.06) "inflated" else "calibrated"
  cat("   null n =", length(p_null), "| median =",
      round(median(p_null), 4), "| frac<0.05 =", round(frac, 4),
      "| verdict:", verdict,
      "| elapsed", round(difftime(Sys.time(), t0, "mins"), 1), "min\n")

  cal <- calibrate_null(p_obs, p_null)
  sig_cal <- !is.na(cal$fdr) & cal$fdr < 0.05
  sig_raw <- fdr_raw < 0.05
  list(name = name, res = res, p_obs = p_obs, p_null = p_null, frac = frac,
       verdict = verdict, fdr_raw = fdr_raw, cal = cal,
       sig_cal = sig_cal, sig_raw = sig_raw,
       n_raw_tx = sum(sig_raw), n_cal_tx = sum(sig_cal),
       genes_raw = unique(res$gene[sig_raw]),
       genes_cal = unique(res$gene[sig_cal]))
}

cat("[7] Salmon arm...\n")
arm_s <- run_arm("salmon", mat_s)
saveRDS(arm_s, file.path(OUT, "rsem_sens_arm_salmon.rds"))
cat("[7b] salmon arm saved.\n")
cat("[8] RSEM arm...\n")
arm_r <- run_arm("rsem", mat_r)
saveRDS(arm_r, file.path(OUT, "rsem_sens_arm_rsem.rds"))
cat("[8b] rsem arm saved.\n")
}

cat("[9] comparison metrics...\n")
tx <- arm_s$res$transcript
stopifnot(identical(tx, arm_r$res$transcript))

# (a) null uniformity  (b) raw vs calibrated discoveries
# (c) significant transcript overlap
jac_sig_raw <- length(intersect(tx[arm_s$sig_raw], tx[arm_r$sig_raw])) /
  length(union(tx[arm_s$sig_raw], tx[arm_r$sig_raw]))
jac_sig_cal <- length(intersect(tx[arm_s$sig_cal], tx[arm_r$sig_cal])) /
  length(union(tx[arm_s$sig_cal], tx[arm_r$sig_cal]))
# (d) CLR effect-size correlation (common universe, all tx + sig subset)
lf_s <- as.numeric(arm_s$res$logFC); lf_r <- as.numeric(arm_r$res$logFC)
ok <- is.finite(lf_s) & is.finite(lf_r)
pear_all <- cor(lf_s[ok], lf_r[ok], method = "pearson")
spear_all <- cor(lf_s[ok], lf_r[ok], method = "spearman")
sig_both <- arm_s$sig_cal & arm_r$sig_cal
pear_sig <- if (sum(sig_both) > 2)
  cor(lf_s[sig_both], lf_r[sig_both], method = "pearson") else NA_real_
dir_conc <- if (sum(sig_both) > 0)
  mean(sign(lf_s[sig_both]) == sign(lf_r[sig_both])) else NA_real_
am_s <- as.numeric(arm_s$res$AmeanCLR); am_r <- as.numeric(arm_r$res$AmeanCLR)
ok2 <- is.finite(am_s) & is.finite(am_r)
pear_am <- cor(am_s[ok2], am_r[ok2], method = "pearson")
# (e) gene-level detection overlap
jac_gene_cal <- length(intersect(arm_s$genes_cal, arm_r$genes_cal)) /
  length(union(arm_s$genes_cal, arm_r$genes_cal))
jac_gene_raw <- length(intersect(arm_s$genes_raw, arm_r$genes_raw)) /
  length(union(arm_s$genes_raw, arm_r$genes_raw))

summary_tbl <- data.table(
  metric = c("n_tx", "n_genes",
             "null_median_p", "null_frac_below_005", "null_verdict",
             "obs_p_below_005",
             "raw_BH_sig_tx", "cal_BH_sig_tx",
             "raw_BH_sig_genes", "cal_BH_sig_genes",
             "sig_tx_jaccard_raw", "sig_tx_jaccard_cal",
             "logFC_pearson_all", "logFC_spearman_all",
             "logFC_pearson_sig_cal", "logFC_direction_concordance_sig_cal",
             "AmeanCLR_pearson",
             "gene_jaccard_raw", "gene_jaccard_cal"),
  salmon = c(length(tx), nlevels(g_sub),
             median(arm_s$p_null, na.rm = TRUE), arm_s$frac, arm_s$verdict,
             mean(arm_s$p_obs < 0.05, na.rm = TRUE),
             arm_s$n_raw_tx, arm_s$n_cal_tx,
             length(arm_s$genes_raw), length(arm_s$genes_cal),
             NA, NA, NA, NA, NA, NA, NA, NA, NA),
  rsem = c(length(tx), nlevels(g_sub),
           median(arm_r$p_null, na.rm = TRUE), arm_r$frac, arm_r$verdict,
           mean(arm_r$p_obs < 0.05, na.rm = TRUE),
           arm_r$n_raw_tx, arm_r$n_cal_tx,
           length(arm_r$genes_raw), length(arm_r$genes_cal),
           jac_sig_raw, jac_sig_cal,
           pear_all, spear_all, pear_sig, dir_conc, pear_am,
           jac_gene_raw, jac_gene_cal)
)

per_tx <- data.table(
  transcript = tx, gene = arm_s$res$gene,
  logFC_salmon = lf_s, logFC_rsem = lf_r,
  AmeanCLR_salmon = am_s, AmeanCLR_rsem = am_r,
  P_salmon = arm_s$p_obs, P_rsem = arm_r$p_obs,
  fdrRaw_salmon = arm_s$fdr_raw, fdrRaw_rsem = arm_r$fdr_raw,
  pCal_salmon = arm_s$cal$p_cal, pCal_rsem = arm_r$cal$p_cal,
  fdrCal_salmon = arm_s$cal$fdr, fdrCal_rsem = arm_r$cal$fdr,
  sigRaw_salmon = arm_s$sig_raw, sigRaw_rsem = arm_r$sig_raw,
  sigCal_salmon = arm_s$sig_cal, sigCal_rsem = arm_r$sig_cal
)

fwrite(summary_tbl, file.path(OUT, "rsem_sens_summary.tsv"), sep = "\t")
fwrite(per_tx, file.path(OUT, "rsem_sens_per_tx.tsv.gz"), sep = "\t")
saveRDS(list(arm_s = arm_s[c("name","res","p_obs","p_null","frac","verdict",
                             "fdr_raw","cal","sig_cal","sig_raw")],
             arm_r = arm_r[c("name","res","p_obs","p_null","frac","verdict",
                             "fdr_raw","cal","sig_cal","sig_raw")],
             metrics = list(jac_sig_raw = jac_sig_raw,
                            jac_sig_cal = jac_sig_cal,
                            pear_all = pear_all, spear_all = spear_all,
                            pear_sig = pear_sig, dir_conc = dir_conc,
                            pear_am = pear_am,
                            jac_gene_raw = jac_gene_raw,
                            jac_gene_cal = jac_gene_cal)),
        file.path(OUT, "rsem_sens.rds"))
cat("[done] summary:\n")
print(summary_tbl)