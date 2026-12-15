## Phase 3 step 7: incremental prognostic value of KAZN transcript ratios
## Fig 4 core: does the ratio feature add survival information beyond
## gene-level expression? Nested Cox models, LRT + delta-AIC + delta-C-index.
suppressMessages({library(data.table); library(TranscriptRatio)})

m <- readRDS("D:/maxim/TranscriptRatio/phase3/phase3_target_matrix.rds")
lin <- 2^m

## --- survival table ---
surv <- fread("D:/20261112_bak/0916/Survival_SupplementalTable_S1_20171025_xena_sp",
              sep = "\t", header = TRUE)
cat("survival rows:", nrow(surv), "\n")

## --- KAZN gene-level expression (sum of transcript TPMs, log2) ---
txids <- fread("D:/maxim/TranscriptRatio/phase3_target_txids.tsv", sep = "\t", header = TRUE)
txids$enst_base <- sub("\\..*$", "", txids$enst)
txids$ensg_base <- sub("\\..*$", "", txids$ensg)
rn_base <- sub("\\..*$", "", rownames(lin))
kazn_rows <- which(rn_base %in% txids$enst_base[txids$ensg_base == "ENSG00000189337"])
cat("KAZN transcripts in matrix:", length(kazn_rows), "\n")
gene_expr <- colSums(lin[kazn_rows, , drop = FALSE])   # total KAZN TPM per sample
gene_log <- log2(gene_expr + 1)

## --- KAZN ratio features: proportions of the 7 transcripts ---
props <- tx_proportions(lin[kazn_rows, , drop = FALSE])  # transcripts x samples
# use the two transcripts with strongest LUAD signal as ratio features,
# plus the full proportion matrix as an alternative
# (props rownames carry version suffixes; match on base IDs)
props_base <- sub("\\..*$", "", rownames(props))
top_tx <- c("ENST00000376030", "ENST00000400797")        # down in tumor (LUAD)
up_tx   <- c("ENST00000376028", "ENST00000503743")        # up in tumor (LUAD)
top_rows <- which(props_base %in% top_tx)
up_rows  <- which(props_base %in% up_tx)

## --- sample mapping ---
smp <- colnames(lin)
suf <- substr(smp, nchar(smp) - 2, nchar(smp))
is_tn <- suf == "-01"                     # primary tumors only for survival
tum_samples <- smp[is_tn]
cat("primary tumor samples:", length(tum_samples), "\n")

## map to survival table by patient (_PATIENT = barcode without sample suffix)
pat_of <- substr(tum_samples, 1, 12)
sv <- surv[match(pat_of, `_PATIENT`)]
cat("matched in survival table:", sum(!is.na(sv$OS)), "\n")

## --- run incremental models per cancer type ---
pheno <- fread("D:/20261112_bak/0916/TCGA_phenotype_denseDataOnlyDownload.tsv",
               sep = "\t", header = TRUE)
dis_of <- pheno$`_primary_disease`[match(tum_samples, pheno$sample)]
names(dis_of) <- tum_samples

cohorts <- c("kidney clear cell carcinoma" = "KIRC",
             "lung adenocarcinoma" = "LUAD",
             "kidney papillary cell carcinoma" = "KIRP",
             "lung squamous cell carcinoma" = "LUSC",
             "stomach adenocarcinoma" = "STAD",
             "breast invasive carcinoma" = "BRCA")

run_one <- function(ct) {
  idx <- which(dis_of == ct & !is.na(sv$OS) & !is.na(sv$OS.time))
  if (length(idx) < 30) return(NULL)
  expr <- gene_log[idx]
  time <- sv$OS.time[idx]
  ## OS column: check values
  ok_t <- !is.na(time) & time > 0
  idx2 <- idx[ok_t]; expr <- expr[ok_t]; time <- time[ok_t]
  status <- ifelse(sv$OS[idx2] %in% c("Dead", "1", "TRUE", "Deceased"), 1L, 0L)
  ## ratio features: proportions of top transcripts
  r_top <- t(props[top_rows, idx2, drop = FALSE])
  r_up  <- t(props[up_rows, idx2, drop = FALSE])
  r_all <- t(props[, idx2, drop = FALSE])
  list(
    top2 = survival_increment(expr, r_top, time, status),
    up2  = survival_increment(expr, r_up, time, status),
    all7 = survival_increment(expr, r_all, time, status)
  )
}

res <- list()
for (ct in names(cohorts)) {
  r <- try(run_one(ct), silent = FALSE)
  if (inherits(r, "try-error")) { cat(ct, "FAILED\n"); next }
  if (is.null(r)) { cat(ct, "too few samples\n"); next }
  for (feat in names(r)) {
    res[[length(res) + 1L]] <- data.table(
      cohort = cohorts[[ct]], feature = feat,
      n = r[[feat]]$n, lrt_p = r[[feat]]$lrt_p,
      delta_aic = r[[feat]]$delta_aic,
      cindex_base = r[[feat]]$cindex_base,
      cindex_full = r[[feat]]$cindex_full,
      delta_cindex = r[[feat]]$delta_cindex
    )
  }
  cat(ct, "done\n")
}
R <- rbindlist(res)
cat("\n=== incremental prognostic value of KAZN ratios ===\n")
print(R[order(R$cohort, R$feature)])
fwrite(R, "D:/maxim/TranscriptRatio/phase3/phase3_survival_incremental.tsv", sep = "\t")
cat("\nsaved phase3_survival_incremental.tsv\n")
