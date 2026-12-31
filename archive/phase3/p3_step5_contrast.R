## Phase 3 step 5: contrast — naive total-expression vs proportion (ratio) test
## For top cohorts, compare: (a) ratio_diff_test (within-gene proportion)
## vs (b) edgeR-style total-expression test. Shows whether signal is
## proportion-specific or also present in totals.
suppressMessages({library(data.table); library(TranscriptRatio); library(edgeR)})

m <- readRDS("D:/maxim/TranscriptRatio/phase3/phase3_target_matrix.rds")
lin <- 2^m
pheno <- fread("D:/20261112_bak/0916/TCGA_phenotype_denseDataOnlyDownload.tsv",
               sep = "\t", header = TRUE)
smp <- colnames(lin)
suf <- substr(smp, nchar(smp) - 2, nchar(smp))
is_tn <- suf %in% c("-01", "-11")
ph <- pheno[match(smp[is_tn], sample), .(disease = `_primary_disease`)]
grp <- factor(ifelse(suf[is_tn] == "-01", "Tumor", "Normal"),
              levels = c("Normal", "Tumor"))
dis <- ph$disease

txids <- fread("D:/maxim/TranscriptRatio/phase3_target_txids.tsv", sep = "\t", header = TRUE)
txids$enst_base <- sub("\\..*$", "", txids$enst)
txids$ensg_base <- sub("\\..*$", "", txids$ensg)
gene_sym <- c("ENSG00000189337"="KAZN","ENSG00000143384"="MCL1",
              "ENSG00000153094"="BCL2L11","ENSG00000179348"="GATA2",
              "ENSG00000136997"="MYC","ENSG00000026508"="CD44",
              "ENSG00000066336"="SPI1","ENSG00000140416"="TPM1",
              "ENSG00000245848"="CEBPA","ENSG00000171552"="BCL2L1",
              "ENSG00000159216"="RUNX1")
rn_base <- sub("\\..*$", "", rownames(lin))
gene_of <- txids$ensg_base[match(rn_base, txids$enst_base)]
symbol_of <- gene_sym[gene_of]

## focus cohorts: KIRC, KIRP, KICH, LUAD, LUSC, STAD, BRCA
focus <- c("kidney clear cell carcinoma", "kidney papillary cell carcinoma",
           "kidney chromophobe", "lung adenocarcinoma",
           "lung squamous cell carcinoma", "stomach adenocarcinoma",
           "breast invasive carcinoma")
focus_genes <- c("KAZN", "MCL1", "BCL2L1", "TPM1", "CD44")

ratio_res <- list(); total_res <- list()
for (d in focus) {
  idx <- which(dis == d)
  if (length(idx) < 10) next
  g_local <- factor(grp[idx], levels = c("Normal", "Tumor"))
  m_cohort <- lin[, idx, drop = FALSE]
  for (sym in focus_genes) {
    gi <- which(symbol_of == sym)
    if (length(gi) < 2) next
    sub <- m_cohort[gi, , drop = FALSE]
    ## (a) proportion test
    rr <- try(ratio_diff_test(sub, g_local), silent = TRUE)
    if (!inherits(rr, "try-error")) {
      rr$disease <- d; rr$symbol <- sym; rr$test <- "ratio"
      ratio_res[[length(ratio_res)+1]] <- rr
    }
    ## (b) naive total-expression test: limma on log2(TPM+1) totals
    ## (Xena matrix is TPM, not counts, so edgeR is not applicable; limma on
    ##  log-transformed totals is the fair naive comparator for proportion vs total)
    tt <- try({
      lg <- log2(sub + 1)
      design <- model.matrix(~g_local)
      fit <- limma::lmFit(lg, design)
      fit <- limma::eBayes(fit)
      t <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "none")
      data.table(transcript = rownames(t), logFC = t$logFC,
                 PValue = t$P.Value, adj.P.Val = t$adj.P.Val)
    }, silent = TRUE)
    if (!inherits(tt, "try-error")) {
      tt$disease <- d; tt$symbol <- sym; tt$test <- "total"
      total_res[[length(total_res)+1]] <- tt
    }
  }
}
R <- rbindlist(ratio_res); T <- rbindlist(total_res)

## per cohort-gene: fraction significant + max|logFC| for each test
summarise <- function(d, testlab) {
  d[, .(frac_sig = mean(adj.P.Val < 0.05), max_abs = max(abs(logFC))),
    by = .(disease, symbol)][, test := testlab]
}
RS <- summarise(R, "ratio"); TS <- summarise(T, "total")
cmp <- merge(RS, TS, by = c("disease","symbol"), suffixes = c(".ratio",".total"))
cmp <- cmp[order(disease, symbol)]
cat("=== ratio (proportion) vs total (edgeR) significance ===\n")
print(cmp[, .(disease, symbol,
              frac_ratio = round(frac_sig.ratio,2), frac_total = round(frac_sig.total,2),
              maxL2_ratio = round(max_abs.ratio,2), maxL2_total = round(max_abs.total,2))])

fwrite(cmp, "D:/maxim/TranscriptRatio/phase3/phase3_ratio_vs_total.tsv", sep = "\t")
cat("\nsaved phase3_ratio_vs_total.tsv\n")
