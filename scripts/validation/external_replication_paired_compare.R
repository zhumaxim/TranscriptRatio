# Compare route 1 (~ tissue) vs route 2 (~ patient + tissue) on SRP432629.
# Both arms share the same transcript universe, matrix, filters, seed,
# and null protocol (~ groups split-half), so differences isolate the
# blocking effect.
suppressPackageStartupMessages(library(data.table))
OUT <- "D:/maxim/work/20261229/se_build"

r1 <- readRDS(file.path(OUT, "planD_arm.rds"))
r2 <- readRDS(file.path(OUT, "planD_paired_arm.rds"))

# align by transcript
tx1 <- r1$res$transcript; tx2 <- r2$res$transcript
stopifnot(identical(tx1, tx2))
p1 <- r1$p_obs; p2 <- r2$p_obs
# (route-1 arm object predates the runs/grp checkpoint fields; transcript
#  alignment already verified identical above)

f1 <- r1$fdr_raw; f2 <- r2$fdr_raw
c1 <- r1$cal$fdr;   c2 <- r2$cal$fdr

sig_raw1 <- !is.na(f1) & f1 < 0.05; sig_raw2 <- !is.na(f2) & f2 < 0.05
sig_cal1 <- !is.na(c1) & c1 < 0.05; sig_cal2 <- !is.na(c2) & c2 < 0.05

g1 <- r1$res$gene; g2 <- r2$res$gene

cat("=== paired vs unpaired (~ tissue -> ~ patient + tissue) ===\n")
cat("null arm identical:",
    identical(r1$p_null, r2$p_null),
    "| frac:", round(r1$frac, 4), "vs", round(r2$frac, 4), "\n\n")

cat("-- observed raw p<0.05 --\n")
cat("  unpaired:", sum(p1 < 0.05, na.rm = TRUE),
    "| paired:", sum(p2 < 0.05, na.rm = TRUE), "\n")
cat("  raw BH tx: unpaired", sum(sig_raw1), "| paired", sum(sig_raw2),
    "| overlap", sum(sig_raw1 & sig_raw2), "\n")
cat("  raw BH genes: unpaired", length(unique(g1[sig_raw1])),
    "| paired", length(unique(g2[sig_raw2])),
    "| overlap", length(intersect(unique(g1[sig_raw1]),
                                  unique(g2[sig_raw2]))), "\n")
cat("  cal BH tx: unpaired", sum(sig_cal1), "| paired", sum(sig_cal2),
    "| Jaccard", round(sum(sig_cal1 & sig_cal2) /
                       sum(sig_cal1 | sig_cal2), 4), "\n")
cat("  cal BH genes: unpaired", length(unique(g1[sig_cal1])),
    "| paired", length(unique(g2[sig_cal2])),
    "| Jaccard", round(length(intersect(unique(g1[sig_cal1]),
                                        unique(g2[sig_cal2]))) /
                       length(union(unique(g1[sig_cal1]),
                                    unique(g2[sig_cal2]))), 4), "\n\n")

# median |logFC| and logFC concordance on the union of raw-significant
lfc1 <- as.numeric(r1$res$logFC); lfc2 <- as.numeric(r2$res$logFC)
u <- sig_raw1 | sig_raw2
cat("-- effect sizes on raw-significant union --\n")
cat("  median |logFC|: unpaired", round(median(abs(lfc1[u]), na.rm = TRUE), 3),
    "| paired", round(median(abs(lfc2[u]), na.rm = TRUE), 3), "\n")
cat("  logFC Pearson (union):", round(cor(lfc1[u], lfc2[u],
                                          use = "complete.obs"), 4), "\n")
cat("  directional concordance:",
    round(100 * mean(sign(lfc1[u]) == sign(lfc2[u]), na.rm = TRUE), 1), "%\n")

# transcripts newly gained by blocking at raw BH
new_raw <- sig_raw2 & !sig_raw1
lost_raw <- sig_raw1 & !sig_raw2
cat("\n-- raw BH gained/lost by blocking --\n")
cat("  gained:", sum(new_raw), "| lost:", sum(lost_raw), "\n")
new_cal <- sig_cal2 & !sig_cal1; lost_cal <- sig_cal1 & !sig_cal2
cat("-- cal BH gained/lost by blocking --\n")
cat("  gained:", sum(new_cal), "| lost:", sum(lost_cal), "\n")

# save comparison table
cmp <- data.table(
  metric = c("null_frac", "null_arm_identical",
             "observed_p_below_005_unpaired", "observed_p_below_005_paired",
             "raw_bh_tx_unpaired", "raw_bh_tx_paired",
             "raw_bh_tx_overlap",
             "raw_bh_genes_unpaired", "raw_bh_genes_paired",
             "cal_bh_tx_unpaired", "cal_bh_tx_paired",
             "cal_bh_tx_jaccard",
             "cal_bh_genes_unpaired", "cal_bh_genes_paired",
             "cal_bh_genes_jaccard",
             "logfc_pearson_union", "directional_concordance_pct",
             "raw_gained_by_blocking", "raw_lost_by_blocking",
             "cal_gained_by_blocking", "cal_lost_by_blocking"),
  value = c(round(r1$frac, 4), identical(r1$p_null, r2$p_null),
            sum(p1 < 0.05, na.rm = TRUE), sum(p2 < 0.05, na.rm = TRUE),
            sum(sig_raw1), sum(sig_raw2), sum(sig_raw1 & sig_raw2),
            length(unique(g1[sig_raw1])), length(unique(g2[sig_raw2])),
            sum(sig_cal1), sum(sig_cal2),
            round(sum(sig_cal1 & sig_cal2) / sum(sig_cal1 | sig_cal2), 4),
            length(unique(g1[sig_cal1])), length(unique(g2[sig_cal2])),
            round(length(intersect(unique(g1[sig_cal1]),
                                   unique(g2[sig_cal2]))) /
                  length(union(unique(g1[sig_cal1]),
                               unique(g2[sig_cal2]))), 4),
            round(cor(lfc1[u], lfc2[u], use = "complete.obs"), 4),
            round(100 * mean(sign(lfc1[u]) == sign(lfc2[u]),
                             na.rm = TRUE), 1),
            sum(new_raw), sum(lost_raw), sum(new_cal), sum(lost_cal)))
fwrite(cmp, file.path(OUT, "planD_paired_vs_unpaired.tsv"))
cat("\ncomparison table written: planD_paired_vs_unpaired.tsv\n")