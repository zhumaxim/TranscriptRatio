# Fix salmon raw sig count + write clean summary table
suppressPackageStartupMessages({library(data.table)})
OUT <- "D:/maxim/work/20261222/se_build"
arm_s <- readRDS(file.path(OUT, "rsem_sens_arm_salmon.rds"))
arm_r <- readRDS(file.path(OUT, "rsem_sens_arm_rsem.rds"))
tx <- arm_s$res$transcript

cat("salmon: n_raw_tx field =", arm_s$n_raw_tx,
    "| sum(sig_raw) =", sum(arm_s$sig_raw),
    "| any NA in fdr_raw =", any(is.na(arm_s$fdr_raw)), "\n")
cat("rsem:   n_raw_tx field =", arm_r$n_raw_tx,
    "| sum(sig_raw) =", sum(arm_r$sig_raw), "\n")

m <- list(
  n_tx = length(tx),
  n_genes = length(unique(arm_s$res$gene)),
  null_median_p_s = median(arm_s$p_null, na.rm = TRUE),
  null_median_p_r = median(arm_r$p_null, na.rm = TRUE),
  null_frac_s = arm_s$frac, null_frac_r = arm_r$frac,
  verdict_s = arm_s$verdict, verdict_r = arm_r$verdict,
  obs_p_s = mean(arm_s$p_obs < 0.05, na.rm = TRUE),
  obs_p_r = mean(arm_r$p_obs < 0.05, na.rm = TRUE),
  raw_tx_s = sum(arm_s$fdr_raw < 0.05, na.rm = TRUE),
  raw_tx_r = sum(arm_r$fdr_raw < 0.05, na.rm = TRUE),
  cal_tx_s = sum(arm_s$cal$fdr < 0.05, na.rm = TRUE),
  cal_tx_r = sum(arm_r$cal$fdr < 0.05, na.rm = TRUE),
  raw_genes_s = length(arm_s$genes_raw), raw_genes_r = length(arm_r$genes_raw),
  cal_genes_s = length(arm_s$genes_cal), cal_genes_r = length(arm_r$genes_cal),
  jac_sig_raw = length(intersect(tx[arm_s$sig_raw], tx[arm_r$sig_raw])) /
    length(union(tx[arm_s$sig_raw], tx[arm_r$sig_raw])),
  jac_sig_cal = length(intersect(tx[arm_s$sig_cal], tx[arm_r$sig_cal])) /
    length(union(tx[arm_s$sig_cal], tx[arm_r$sig_cal])),
  lf_s = as.numeric(arm_s$res$logFC), lf_r = as.numeric(arm_r$res$logFC),
  sig_both = arm_s$sig_cal & arm_r$sig_cal
)
ok <- is.finite(m$lf_s) & is.finite(m$lf_r)
m$pear_all <- cor(m$lf_s[ok], m$lf_r[ok], method = "pearson")
m$spear_all <- cor(m$lf_s[ok], m$lf_r[ok], method = "spearman")
m$pear_sig <- cor(m$lf_s[m$sig_both], m$lf_r[m$sig_both], method = "pearson")
m$dir_conc <- mean(sign(m$lf_s[m$sig_both]) == sign(m$lf_r[m$sig_both]))
m$pear_am <- cor(as.numeric(arm_s$res$AmeanCLR),
                 as.numeric(arm_r$res$AmeanCLR), method = "pearson")
m$jac_gene_raw <- length(intersect(arm_s$genes_raw, arm_r$genes_raw)) /
  length(union(arm_s$genes_raw, arm_r$genes_raw))
m$jac_gene_cal <- length(intersect(arm_s$genes_cal, arm_r$genes_cal)) /
  length(union(arm_s$genes_cal, arm_r$genes_cal))

summary_tbl <- data.table(
  metric = c("n_tx","n_genes","null_median_p","null_frac_below_005",
             "null_verdict","obs_p_below_005","raw_BH_sig_tx","cal_BH_sig_tx",
             "raw_BH_sig_genes","cal_BH_sig_genes","sig_tx_jaccard_raw",
             "sig_tx_jaccard_cal","logFC_pearson_all","logFC_spearman_all",
             "logFC_pearson_sig_cal",
             "logFC_direction_concordance_sig_cal","AmeanCLR_pearson",
             "gene_jaccard_raw","gene_jaccard_cal"),
  salmon = c(m$n_tx, m$n_genes, m$null_median_p_s, m$null_frac_s,
             m$verdict_s, m$obs_p_s, m$raw_tx_s, m$cal_tx_s,
             m$raw_genes_s, m$cal_genes_s,
             m$jac_sig_raw, m$jac_sig_cal, m$pear_all, m$spear_all,
             m$pear_sig, m$dir_conc, m$pear_am, m$jac_gene_raw,
             m$jac_gene_cal),
  rsem = c(m$n_tx, m$n_genes, m$null_median_p_r, m$null_frac_r,
           m$verdict_r, m$obs_p_r, m$raw_tx_r, m$cal_tx_r,
           m$raw_genes_r, m$cal_genes_r,
           m$jac_sig_raw, m$jac_sig_cal, m$pear_all, m$spear_all,
           m$pear_sig, m$dir_conc, m$pear_am, m$jac_gene_raw,
           m$jac_gene_cal)
)
fwrite(summary_tbl, file.path(OUT, "rsem_sens_summary.tsv"), sep = "\t")
cat("saved rsem_sens_summary.tsv\n")
print(summary_tbl)