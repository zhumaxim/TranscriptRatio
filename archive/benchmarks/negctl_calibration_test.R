## Empirical negative-control calibration test.
## 30 random multi-transcript genes are NOT expected to show tumour-vs-normal
## transcript switching, so a well-calibrated test should report a significant
## fraction near the nominal FDR.
## Matrix is log2-scale TPM -> restore with 2^x; drop samples with zero total
## expression (log2 floor artifacts); test per gene with ratio_diff_test.
suppressMessages({library(data.table); library(TranscriptRatio)})

inp <- "D:/maxim/TranscriptRatio/benchmarks/negctl_random_matrix.rds"
out_tsv <- "D:/maxim/TranscriptRatio/benchmarks/negctl_calibration_results.tsv"
obj <- readRDS(inp)
mat <- obj$mat; samples <- obj$samples; genes <- obj$genes
cat("matrix:", paste(dim(mat), collapse=" x "), "| genes:", length(genes), "\n")

## --- restore linear scale ---
lin <- 2^mat
rm(mat)

## --- sample QC: drop samples with zero total expression ---
tot <- colSums(lin)
keep_smp <- tot > 0
cat("samples kept (total>0):", sum(keep_smp), "/", length(samples), "\n")
lin <- lin[, keep_smp, drop=FALSE]
samples <- samples[keep_smp]

## --- tumour (-01) vs normal (-11) only ---
suf <- substr(samples, nchar(samples)-2, nchar(samples))
is_tcga <- startsWith(samples, "TCGA-")
keep <- which(is_tcga & (suf == "-01" | suf == "-11"))
lin <- lin[, keep, drop=FALSE]
samples <- samples[keep]
grp <- factor(ifelse(substr(samples, nchar(samples)-2, nchar(samples)) == "-01",
                     "Tumor", "Normal"), levels = c("Normal","Tumor"))
cat("Tumor:", sum(grp=="Tumor"), " Normal:", sum(grp=="Normal"), "\n")

## --- gene assignment: versionless rowname -> t2g ---
t2g <- fread("D:/20261112_bak/0916/tx2gene_gencode_v26.tsv", header=FALSE)
setnames(t2g, c("tx","gene"))
t2g$tx_base <- sub("\\..*$", "", t2g$tx)
rn_base <- sub("\\..*$", "", rownames(lin))
gene_of <- t2g$gene[match(rn_base, t2g$tx_base)]
cat("rows matched to gene:", sum(!is.na(gene_of)), "/", length(rn_base), "\n")

## --- per-gene TR test ---
all_res <- list()
for (g in unique(gene_of)) {
  idx <- which(gene_of == g)
  if (length(idx) < 2) { cat("skip single-tx gene", g, "\n"); next }
  sub <- lin[idx, , drop=FALSE]
  ## drop samples with zero library size within this gene block
  lz <- colSums(sub)
  n_drop <- sum(lz == 0)
  if (n_drop > 0) {
    keep2 <- lz > 0
    sub <- sub[, keep2, drop=FALSE]
    grp2 <- grp[keep2]
    cat(sprintf("%s: dropped %d zero-lib samples\n", g, n_drop))
  } else grp2 <- grp
  tr <- try(ratio_diff_test(sub, grp2), silent=TRUE)
  if (!inherits(tr, "try-error")) {
    tr <- as.data.table(tr)
    pcol <- if ("P.Value" %in% names(tr)) "P.Value" else "p"
    tcol <- if ("t" %in% names(tr)) "t" else "stat"
    tr[, c("gene","p","stat") := list(g, get(pcol), get(tcol))]
    all_res[[length(all_res)+1L]] <- tr
  } else cat("TR failed for", g, ":", conditionMessage(attr(tr,"condition")), "\n")
}
res <- rbindlist(all_res, fill=TRUE)
cat("\n=== total tested transcripts:", nrow(res), "===\n")

## --- calibration summary ---
res[, adjP := p.adjust(p, method="BH"), by=gene]
summ <- res[, .(
  n_tx = uniqueN(transcript),
  n_sig_05 = sum(p < 0.05),
  frac_sig_05 = mean(p < 0.05),
  n_sig_fdr = sum(adjP < 0.05),
  frac_fdr = mean(adjP < 0.05),
  max_abs_stat = max(abs(stat))
), by=gene][order(gene)]
cat("\n=== per-gene summary ===\n")
print(summ)
cat("\nOVERALL frac p<0.05:", round(mean(res$p < 0.05), 4),
    "| frac BH-FDR<0.05:", round(mean(res$adjP < 0.05), 4), "\n")
cat("genes with >=1 FDR-significant tx:", sum(summ$n_sig_fdr > 0), "/", nrow(summ), "\n")

fwrite(res, out_tsv, sep="\t")
cat("saved", out_tsv, "\n")
cat("NEGCTL CALIBRATION DONE\n")