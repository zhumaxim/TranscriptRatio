## End-to-end validation on real KAZN data (LUAD cohort)
library(TranscriptRatio)

cat("=== Load LUAD KAZN isoform matrix ===\n")
# File is comma-separated; values are log2(TPM+eps), floor -9.9658 = log2(0.001).
# Proportions require the linear scale, so back-transform before analysis.
mat_log <- read_tx_matrix("D:/20261112_bak/0916/LUAD_expression.csv", sep = ",")
mat <- 2^mat_log
cat("dim:", dim(mat), "\n")
cat("transcripts:", rownames(mat), "\n")
cat("first 3 samples:", head(colnames(mat), 3), "\n")
cat("value range (linear TPM-ish scale):",
    round(range(mat, na.rm = TRUE), 3), "\n")

cat("\n=== Identify tumor vs normal ===\n")
# TCGA barcode: -01/-02 = tumor, -11 = solid tissue normal
bc <- colnames(mat)
keep <- !grepl("-02$", bc)                 # drop 2 metastasis samples
mat <- mat[, keep, drop = FALSE]
bc <- bc[keep]
grp <- ifelse(grepl("-11$", bc), "Normal", "Tumor")
cat("Tumor:", sum(grp == "Tumor"), " Normal:", sum(grp == "Normal"), "\n")

cat("\n=== Ratio test ===\n")
res <- ratio_diff_test(mat, grp)
print(res)

cat("\n=== Cluster structure ===\n")
cl <- cluster_tx(mat, k = 2)
cat("clusters:", cl$cluster, "\n")
cat("within:", round(cl$within_mean, 3),
    "between:", round(cl$between_mean, 3),
    "separation:", round(cl$separation, 3), "\n")

cat("\n=== Proportions summary ===\n")
p <- tx_proportions(mat)
cat("Mean proportions (Tumor):\n")
print(rowMeans(p[, grp == "Tumor", drop = FALSE]))
cat("Mean proportions (Normal):\n")
print(rowMeans(p[, grp == "Normal", drop = FALSE]))

cat("\n=== Waterfall plot ===\n")
wp <- plot_ratio_waterfall(mat, grp)
ggsave2 <- ggplot2::ggsave
ggsave2("D:/maxim/TranscriptRatio/output_kazn_luad_waterfall.png",
        wp, width = 10, height = 5, dpi = 300)
cat("Saved waterfall plot.\n")

cat("\n=== Cluster heatmap ===\n")
ch <- plot_cluster_heatmap(cl)
ggsave2("D:/maxim/TranscriptRatio/output_kazn_luad_cluster_heatmap.png",
        ch, width = 6, height = 5, dpi = 300)
cat("Saved cluster heatmap.\n")

cat("\nALL DONE\n")
