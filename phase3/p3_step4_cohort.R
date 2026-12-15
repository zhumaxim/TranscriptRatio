## Phase 3 step 4: per-cohort (cancer type) stratified ratio tests
## Use phenotype _primary_disease to split samples; run ratio_diff_test per
## cohort per gene; rank cohorts by signal strength.
suppressMessages({library(data.table); library(TranscriptRatio)})

m <- readRDS("D:/maxim/TranscriptRatio/phase3/phase3_target_matrix.rds")
lin <- 2^m   # back-transform log2 -> linear

pheno <- fread("D:/20261112_bak/0916/TCGA_phenotype_denseDataOnlyDownload.tsv",
               sep = "\t", header = TRUE)
cat("pheno rows:", nrow(pheno), "\n")
cat("primary diseases:", uniqueN(pheno$`_primary_disease`), "\n")

## sample type: keep Tumor (-01) and Normal (-11) only
smp <- colnames(lin)
suf <- substr(smp, nchar(smp) - 2, nchar(smp))
is_tn <- suf %in% c("-01", "-11")
cat("tumor+normal samples in matrix:", sum(is_tn), "\n")

## map samples to disease + group
ph <- pheno[match(smp[is_tn], sample), .(sample, sample_type_id, disease = `_primary_disease`)]
grp <- ifelse(suf[is_tn] == "-01", "Tumor", "Normal")
dis <- ph$disease

## gene / symbol assignment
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
tx_count <- table(gene_of)
multi_genes <- names(tx_count)[tx_count >= 2]

## cohort sample counts (tumor & normal)
cohort_tab <- data.table(disease = dis, grp = grp)[, .(n = .N), by = .(disease, grp)]
cat("\n=== cohorts with both tumor & normal >= 5 ===\n")
wide <- dcast(cohort_tab, disease ~ grp, value.var = "n", fill = 0)
wide <- wide[Tumor >= 5 & Normal >= 5]
wide <- wide[order(-Tumor)]
print(wide)

## run per cohort per gene (only genes with >=2 tx, cohorts with >=5 each group)
results <- list()
for (d in unique(wide$disease)) {
  idx <- which(dis == d)
  if (length(idx) < 10) next
  g_local <- factor(grp[idx], levels = c("Normal", "Tumor"))
  m_cohort <- lin[, idx, drop = FALSE]
  for (g in multi_genes) {
    gi <- which(gene_of == g)
    if (length(gi) < 2) next
    sub <- m_cohort[gi, , drop = FALSE]
    sym <- unique(symbol_of[gi])
    res <- try(ratio_diff_test(sub, g_local), silent = TRUE)
    if (inherits(res, "try-error")) next
    res$symbol <- sym; res$disease <- d
    res$n_tumor <- sum(g_local == "Tumor"); res$n_normal <- sum(g_local == "Normal")
    results[[length(results) + 1L]] <- res
  }
}
all_res <- rbindlist(results)
cat("\ntotal cohort-gene-tx tests:", nrow(all_res), "\n")

## per cohort-gene summary: fraction of transcripts significant + max |logFC|
cg <- all_res[, .(
  n_tx = uniqueN(transcript),
  n_sig = sum(adj.P.Val < 0.05),
  frac_sig = mean(adj.P.Val < 0.05),
  max_abs_logFC = max(abs(logFC)),
  mean_abs_logFC_sig = mean(abs(logFC[adj.P.Val < 0.05]))
), by = .(disease, symbol)]

## rank: cohorts where KAZN (or any gene) shows strong signal
cat("\n=== top cohort-gene combos by frac_sig (n_tx>=4) ===\n")
top <- cg[n_tx >= 4][order(-frac_sig, -max_abs_logFC)][1:30]
print(top)

fwrite(all_res, "D:/maxim/TranscriptRatio/phase3/phase3_cohort_results.tsv", sep = "\t")
fwrite(cg, "D:/maxim/TranscriptRatio/phase3/phase3_cohort_gene_summary.tsv", sep = "\t")
cat("\nsaved phase3_cohort_results.tsv + phase3_cohort_gene_summary.tsv\n")
