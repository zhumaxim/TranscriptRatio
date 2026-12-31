## Phase 3 step 3: per-gene ratio_diff_test across TCGA tumor vs normal
## Back-transform log2 -> linear, then per-gene CLR proportion test.
suppressMessages({library(data.table); library(TranscriptRatio)})

m <- readRDS("D:/maxim/TranscriptRatio/phase3/phase3_target_matrix.rds")
cat("matrix:", dim(m), "\n")

## back-transform log2 -> linear TPM-like scale
lin <- 2^m
cat("linear range:", range(lin, na.rm = TRUE), "\n")

## sample groups from barcode suffix
smp <- colnames(lin)
suf <- substr(smp, nchar(smp) - 2, nchar(smp))
grp <- ifelse(suf == "-01", "Tumor", "Normal")
grp <- factor(grp, levels = c("Normal", "Tumor"))
cat("Tumor:", sum(grp == "Tumor"), " Normal:", sum(grp == "Normal"), "\n")

## gene assignment from txid prefix (G<ensg base> is not in rownames; use tx2gene)
txids <- fread("D:/maxim/TranscriptRatio/phase3_target_txids.tsv", sep = "\t", header = TRUE)
txids$enst_base <- sub("\\..*$", "", txids$enst)
txids$ensg_base <- sub("\\..*$", "", txids$ensg)
## gene symbol map from step1 output
gene_sym <- c("ENSG00000189337"="KAZN","ENSG00000143384"="MCL1",
              "ENSG00000153094"="BCL2L11","ENSG00000179348"="GATA2",
              "ENSG00000136997"="MYC","ENSG00000026508"="CD44",
              "ENSG00000066336"="SPI1","ENSG00000140416"="TPM1",
              "ENSG00000245848"="CEBPA","ENSG00000171552"="BCL2L1",
              "ENSG00000159216"="RUNX1")

rn_base <- sub("\\..*$", "", rownames(lin))
gene_of <- txids$ensg_base[match(rn_base, txids$enst_base)]
symbol_of <- gene_sym[gene_of]
cat("genes matched:", sum(!is.na(gene_of)), "/", length(gene_of), "\n")

## drop single-transcript genes (CEBPA has 1 -> no proportion test possible)
tx_count <- table(gene_of)
multi_genes <- names(tx_count)[tx_count >= 2]
cat("genes with >=2 transcripts:", length(multi_genes), "\n")
print(tx_count)

keep <- gene_of %in% multi_genes
m2 <- lin[keep, , drop = FALSE]
g2 <- gene_of[keep]
s2 <- symbol_of[keep]

## run per-gene ratio_diff_test gene-by-gene (each gene is an independent block)
results <- list()
for (g in unique(g2)) {
  idx <- which(g2 == g)
  sub <- m2[idx, , drop = FALSE]
  sym <- unique(s2[idx])
  res <- try(ratio_diff_test(sub, grp), silent = TRUE)
  if (inherits(res, "try-error")) {
    cat("FAILED", sym, ":", conditionMessage(attr(res,"condition")), "\n"); next
  }
  res$symbol <- sym
  res$n_tx <- nrow(res)
  results[[length(results) + 1L]] <- res
}
all_res <- rbindlist(results)
cat("\n=== total transcripts tested:", nrow(all_res), "===\n")

## summary per gene
summ <- all_res[, .(
  n_tx = uniqueN(transcript),
  n_sig_FDR05 = sum(adj.P.Val < 0.05),
  frac_sig = mean(adj.P.Val < 0.05),
  max_abs_logFC = max(abs(logFC)),
  top_tx = transcript[which.max(abs(logFC))],
  top_logFC = logFC[which.max(abs(logFC))]
), by = symbol][order(-frac_sig)]
cat("\n=== per-gene summary ===\n")
print(summ)

fwrite(all_res, "D:/maxim/TranscriptRatio/phase3/phase3_ratio_results.tsv", sep = "\t")
fwrite(summ, "D:/maxim/TranscriptRatio/phase3/phase3_gene_summary.tsv", sep = "\t")
cat("\nsaved phase3_ratio_results.tsv + phase3_gene_summary.tsv\n")
