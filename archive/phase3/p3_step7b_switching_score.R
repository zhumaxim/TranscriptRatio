## Phase 3 step 7b: single switching-score incremental Cox
## Motivation: step 7's `all7` feature put all 7 transcript proportions
## into the full model -> 7 collinear covariates (they sum to 1), which
## over-parameterises and dilutes the LRT / delta-C-index. This is a
## plausible reason KIRC/LUAD came out negative.
##
## Fix: compress the proportion vector into ONE contrast feature,
##   switching_score = log2( (sum of top2 down-transcript props)
##                          / (sum of up2 up-transcript props) )
## one degree of freedom, directly interpretable as "switching direction".
## Compare against the step-7 features (top2 / up2 / all7) per cohort.
suppressMessages({library(data.table); library(TranscriptRatio)})

m <- readRDS("D:/maxim/TranscriptRatio/phase3/phase3_target_matrix.rds")
lin <- 2^m

## --- survival table ---
surv <- fread("D:/20261112_bak/0916/Survival_SupplementalTable_S1_20171025_xena_sp",
              sep = "\t", header = TRUE)

## --- KAZN gene-level expression (sum of transcript TPMs, log2) ---
txids <- fread("D:/maxim/TranscriptRatio/phase3_target_txids.tsv", sep = "\t", header = TRUE)
txids$enst_base <- sub("\\..*$", "", txids$enst)
txids$ensg_base <- sub("\\..*$", "", txids$ensg)
rn_base <- sub("\\..*$", "", rownames(lin))
kazn_rows <- which(rn_base %in% txids$enst_base[txids$ensg_base == "ENSG00000189337"])
cat("KAZN transcripts in matrix:", length(kazn_rows), "\n")
gene_expr <- colSums(lin[kazn_rows, , drop = FALSE])
gene_log <- log2(gene_expr + 1)

## --- proportions + switching score ---
props <- tx_proportions(lin[kazn_rows, , drop = FALSE])  # transcripts x samples
props_base <- sub("\\..*$", "", rownames(props))
top_tx <- c("ENST00000376030", "ENST00000400797")        # down in tumor (LUAD)
up_tx   <- c("ENST00000376028", "ENST00000503743")        # up in tumor (LUAD)
top_rows <- which(props_base %in% top_tx)
up_rows  <- which(props_base %in% up_tx)

## switching score: log2(sum top2 props / sum up2 props), per sample
p_top <- colSums(props[top_rows, , drop = FALSE])
p_up  <- colSums(props[up_rows, , drop = FALSE])
eps <- 1e-6
switch_score <- log2((p_top + eps) / (p_up + eps))
cat("switch_score range:", round(range(switch_score, na.rm = TRUE), 3), "\n")

## --- sample mapping ---
smp <- colnames(lin)
suf <- substr(smp, nchar(smp) - 2, nchar(smp))
tum_samples <- smp[suf == "-01"]
pat_of <- substr(tum_samples, 1, 12)
sv <- surv[match(pat_of, `_PATIENT`)]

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
  time <- sv$OS.time[idx]
  ok_t <- !is.na(time) & time > 0
  idx2 <- idx[ok_t]; expr <- gene_log[idx2]; time <- time[ok_t]
  status <- ifelse(sv$OS[idx2] %in% c("Dead", "1", "TRUE", "Deceased"), 1L, 0L)

  ## single switching-score feature (1 df)
  r_ss <- switch_score[idx2]
  ## reference features from step 7 for comparison
  r_top <- t(props[top_rows, idx2, drop = FALSE])
  r_up  <- t(props[up_rows, idx2, drop = FALSE])
  r_all <- t(props[, idx2, drop = FALSE])

  list(
    switch = survival_increment(expr, r_ss, time, status),
    top2   = survival_increment(expr, r_top, time, status),
    up2    = survival_increment(expr, r_up, time, status),
    all7   = survival_increment(expr, r_all, time, status)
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
R[, lrt_p := round(lrt_p, 4)]
R[, delta_aic := round(delta_aic, 2)]
R[, delta_cindex := round(delta_cindex, 4)]

cat("\n=== step 7b: switching-score vs step-7 features ===\n")
print(R[order(cohort, feature)])
fwrite(R, "D:/maxim/TranscriptRatio/phase3/phase3_survival_switching.tsv", sep = "\t")
cat("\nsaved phase3_survival_switching.tsv\n")

## --- focused comparison: switch feature per cohort ---
cat("\n=== switching-score feature only ===\n")
print(R[feature == "switch", .(cohort, n, lrt_p, delta_aic, delta_cindex)])
