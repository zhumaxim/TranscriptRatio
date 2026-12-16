## Real-data head-to-head: TranscriptRatio vs diffSplice on Xena expected_count.
## Tumor (-01) vs Normal (-11), per target gene. Counts are RSEM expected_count
## (EM fractional counts, count-scale) -> voomLmFit + diffSplice is the
## documented non-RSEM-integer path; we note the fractional-count caveat.
suppressMessages({
  library(data.table); library(TranscriptRatio)
  library(edgeR); library(limma)
})

inp <- "D:/maxim/TranscriptRatio/benchmarks/real_counts_target_matrix.rds"
obj <- readRDS(inp)
mat <- obj$mat; samples <- obj$samples
cat("matrix:", dim(mat), "\n")

txids <- fread("D:/maxim/TranscriptRatio/phase3_target_txids.tsv")
txids$enst_base <- sub("\\..*$", "", txids$enst)
txids$ensg_base <- sub("\\..*$", "", txids$ensg)   # strip version (defensive)

## --- sample filtering: keep TCGA tumor/normal only ---
suf <- substr(samples, nchar(samples) - 2, nchar(samples))
is_tcga <- startsWith(samples, "TCGA-")
keep_smp <- which(is_tcga & (suf == "-01" | suf == "-11"))
cat("kept TCGA tumor/normal samples:", length(keep_smp), "\n")
cnt <- mat[, keep_smp, drop = FALSE]
smp2 <- samples[keep_smp]
suf2 <- substr(smp2, nchar(smp2) - 2, nchar(smp2))
grp <- factor(ifelse(suf2 == "-01", "Tumor", "Normal"),
              levels = c("Normal", "Tumor"))
cat("Tumor:", sum(grp == "Tumor"), " Normal:", sum(grp == "Normal"), "\n")

## --- gene assignment ---
rn_base <- rownames(cnt)
gene_of <- txids$ensg_base[match(rn_base, txids$enst_base)]
cat("rows matched to gene:", sum(!is.na(gene_of)), "/", length(rn_base), "\n")

gene_sym <- c("ENSG00000189337"="KAZN","ENSG00000143384"="MCL1",
              "ENSG00000153094"="BCL2L11","ENSG00000179348"="GATA2",
              "ENSG00000136997"="MYC","ENSG00000026508"="CD44",
              "ENSG00000066336"="SPI1","ENSG00000140416"="TPM1",
              "ENSG00000245848"="CEBPA","ENSG00000171552"="BCL2L1",
              "ENSG00000159216"="RUNX1")

## --- per-gene head-to-head ---
all_res <- list()
got_global <- as.integer(factor(gene_of))
for (g in unique(gene_of)) {
  idx <- which(gene_of == g)
  if (length(idx) < 2) { cat("skip single-tx gene", gene_sym[g], "\n"); next }
  sub <- cnt[idx, , drop = FALSE]
  got <- got_global[idx]
  sym <- unique(gene_sym[g])

  ## drop samples with zero library size within this gene block
  ## (RSEM expected_count can be 0 for all tx of a gene in some samples;
  ##  voomLmFit cannot handle zero lib sizes). Apply to BOTH methods.
  lz <- colSums(sub)
  n_drop <- sum(lz == 0)
  if (n_drop > 0) {
    keep <- lz > 0
    sub <- sub[, keep, drop = FALSE]
    grp2 <- grp[keep]
    cat(sprintf("%s: dropped %d zero-lib samples\n", sym, n_drop))
  } else {
    grp2 <- grp
  }

  ## TranscriptRatio
  tr <- try(ratio_diff_test(sub, grp2), silent = TRUE)
  if (!inherits(tr, "try-error")) {
    tr <- as.data.table(tr)
    pcol <- if ("P.Value" %in% names(tr)) "P.Value" else "p"
    tcol <- if ("t" %in% names(tr)) "t" else "stat"
    tr[, c("method", "symbol", "p", "stat") :=
         list("TranscriptRatio", sym, get(pcol), get(tcol))]
    all_res[[length(all_res)+1L]] <- tr
  } else cat("TR failed", sym, "\n")

  ## diffSplice: DGEList -> normLibSizes -> voomLmFit -> diffSplice
  ds_res <- try({
    y <- edgeR::DGEList(counts = sub)
    y <- edgeR::normLibSizes(y)
    design <- model.matrix(~grp2)
    v <- edgeR::voomLmFit(y, design)
    ds <- limma::diffSplice(v, geneid = got, verbose = FALSE)
    ## CORRECTED 2026-12-16: group contrast is the SECOND column of
    ## diffSplice's output matrix ([,1] is the intercept / average-usage
    ## test). See benchmarks/diag_diffsplice_coef2.R.
    coef <- 2L
    data.table(transcript = rownames(sub), method = "diffSplice",
               p = as.numeric(ds$p.value[, coef]),
               stat = as.numeric(ds$t[, coef]), symbol = sym)
  }, silent = TRUE)
  if (!inherits(ds_res, "try-error")) {
    all_res[[length(all_res)+1L]] <- ds_res
  } else cat("diffSplice failed", sym, ":",
             conditionMessage(attr(ds_res, "condition")), "\n")
}

res <- rbindlist(all_res, fill = TRUE)
cat("\n=== total tested rows:", nrow(res), "===\n")

## per-gene summary: n_sig at 0.05, max|logFC|, per method
summ <- res[, .(
  n_tx = uniqueN(transcript),
  n_sig = sum(p < 0.05),
  frac_sig = mean(p < 0.05),
  max_abs_stat = max(abs(stat))
), by = .(symbol, method)][order(symbol, method)]
cat("\n=== per-gene summary ===\n")
print(summ)

## FDR-adjusted comparison (BH within each gene+method)
res[, adjP := p.adjust(p, method = "BH"), by = .(symbol, method)]
summ2 <- res[, .(n_sig_fdr = sum(adjP < 0.05), frac_fdr = mean(adjP < 0.05)),
             by = .(symbol, method)][order(symbol, method)]
cat("\n=== FDR-adjusted summary ===\n")
print(summ2)

fwrite(res,  "D:/maxim/TranscriptRatio/benchmarks/real_head2head_results.tsv", sep="\t")
fwrite(summ, "D:/maxim/TranscriptRatio/benchmarks/real_head2head_summary.tsv", sep="\t")
cat("\nsaved real_head2head_results.tsv + summary\n")
cat("REAL HEAD-TO-HHEAD DONE\n")
