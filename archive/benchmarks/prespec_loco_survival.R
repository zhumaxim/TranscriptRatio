## P2-5: survival feature-selection transparency + leave-one-cohort-out.
##
## Reviewer concern: top2/up2 transcripts were chosen by looking at which
## KAZN isoforms are down/up in tumours (i.e. post-hoc, outcome-informed).
## Two pre-specified, data-independent selection rules are tested instead:
##   (A) variance-max: the 2 transcripts with the largest within-cohort
##       proportion variance (no group labels used);
##   (B) PC1: first principal component of the 7-transcript proportion matrix,
##       signed so that the score separates samples (sign fixed by PC1 itself).
## Additionally a leave-one-cohort-out (LOCO) validation: the switching
## direction (which isoforms are "down" vs "up") is defined on 5 cohorts, then
## the switching score is tested on the held-out cohort. If LUAD/KIRP signals
## survive LOCO they are not pure post-hoc fitting.

suppressMessages({library(data.table); library(TranscriptRatio)})

m <- readRDS("D:/maxim/TranscriptRatio/phase3/phase3_target_matrix.rds")
lin <- 2^m
surv <- fread("D:/20261112_bak/0916/Survival_SupplementalTable_S1_20171025_xena_sp",
              sep = "\t", header = TRUE)
pheno <- fread("D:/20261112_bak/0916/TCGA_phenotype_denseDataOnlyDownload.tsv",
               sep = "\t", header = TRUE)

txids <- fread("D:/maxim/TranscriptRatio/phase3_target_txids.tsv", sep = "\t", header = TRUE)
txids$enst_base <- sub("\\..*$", "", txids$enst)
txids$ensg_base <- sub("\\..*$", "", txids$ensg)
kazn_rows <- which(txids$enst_base[txids$ensg_base == "ENSG00000189337"] %in%
                     sub("\\..*$", "", rownames(lin)))
kazn_rows <- which(sub("\\..*$", "", rownames(lin)) %in%
                     txids$enst_base[txids$ensg_base == "ENSG00000189337"])
cat("KAZN transcripts:", length(kazn_rows), "\n")

props <- tx_proportions(lin[kazn_rows, , drop = FALSE])   # tx x samples
props_base <- sub("\\..*$", "", rownames(props))
props_t <- t(props)                                       # samples x tx

gene_expr <- colSums(lin[kazn_rows, , drop = FALSE])
gene_log <- log2(gene_expr + 1)

smp <- colnames(lin)
suf <- substr(smp, nchar(smp) - 2, nchar(smp))
tum_samples <- smp[suf == "-01"]
pat_of <- substr(tum_samples, 1, 12)
sv <- surv[match(pat_of, surv$`_PATIENT`)]

dis_of <- pheno$`_primary_disease`[match(tum_samples, pheno$sample)]
names(dis_of) <- tum_samples

cohorts <- c("kidney clear cell carcinoma" = "KIRC",
             "lung adenocarcinoma" = "LUAD",
             "kidney papillary cell carcinoma" = "KIRP",
             "lung squamous cell carcinoma" = "LUSC",
             "stomach adenocarcinoma" = "STAD",
             "breast invasive carcinoma" = "BRCA")

## ---- pre-specified selection rules (data-independent of group labels) ----
## (A) variance-max: 2 transcripts with largest within-cohort proportion variance
## (B) PC1: first PC of the 7 proportions, score = PC1 projection
select_features <- function(P) {
  ## P: samples x tx proportion matrix for one cohort
  v <- apply(P, 2, stats::var, na.rm = TRUE)
  top2_var <- order(v, decreasing = TRUE)[1:2]
  pc <- prcomp(P, center = TRUE, scale. = FALSE)
  list(var_top2 = top2_var,
       pc1 = pc$x[, 1],
       pc1_load = pc$rotation[, 1])
}

run_cohort <- function(ct, P_override = NULL, label_set = NULL) {
  ## cohort tumour sample names (from phenotype mapping)
  ct_samples <- names(dis_of)[dis_of == ct]
  ct_samples <- ct_samples[!is.na(sv$OS) & !is.na(sv$OS.time)]
  if (length(ct_samples) < 30) return(NULL)
  ## align survival by patient id
  pat <- substr(ct_samples, 1, 12)
  svidx <- match(pat, surv$`_PATIENT`)
  ok <- !is.na(svidx) & !is.na(surv$OS.time[svidx]) & surv$OS.time[svidx] > 0
  ct_samples <- ct_samples[ok]; svidx <- svidx[ok]
  time <- surv$OS.time[svidx]
  status <- ifelse(surv$OS[svidx] %in% c("Dead","1","TRUE","Deceased"), 1L, 0L)
  ## gene expression aligned by SAMPLE NAME (gene_log is over all matrix cols)
  expr <- gene_log[match(ct_samples, colnames(lin))]
  ## proportion matrix aligned by sample name
  P <- props_t[match(ct_samples, rownames(props_t)), , drop = FALSE]
  if (!is.null(P_override)) P <- P_override[match(ct_samples, rownames(P_override)), , drop = FALSE]

  feats <- select_features(P)

  ## (A) variance-max score: log2(sum top2-var props / sum of the REST)
  top2 <- feats$var_top2
  rest <- setdiff(seq_len(ncol(P)), top2)
  score_var <- log2((rowSums(P[, top2, drop=FALSE]) + 1e-6) /
                      (rowSums(P[, rest, drop=FALSE]) + 1e-6))

  ## (B) PC1 score (sign arbitrary; Cox significance is sign-invariant)
  score_pc1 <- feats$pc1

  list(var_top2 = survival_increment(expr, score_var, time, status),
       pc1      = survival_increment(expr, score_pc1, time, status),
       n = length(ct_samples))
}

cat("\n=== pre-specified feature rules (variance-max, PC1) per cohort ===\n")
res <- list()
for (ct in names(cohorts)) {
  r <- try(run_cohort(ct), silent = FALSE)
  if (inherits(r, "try-error")) { cat(ct, "FAILED: ", conditionMessage(attr(r, "condition")), "\n"); next }
  if (is.null(r)) { cat(ct, "too few\n"); next }
  for (feat in names(r)) {
    if (feat == "n") next
    res[[length(res)+1]] <- data.table(
      cohort = cohorts[[ct]], feature = feat, n = r$n,
      lrt_p = r[[feat]]$lrt_p, delta_aic = r[[feat]]$delta_aic,
      delta_cindex = r[[feat]]$delta_cindex)
  }
  cat(ct, "done\n")
}
R <- rbindlist(res)
R[, lrt_p := round(lrt_p, 4)]
print(R[order(cohort, feature)])
fwrite(R, "D:/maxim/TranscriptRatio/benchmarks/prespec_feature_rules.tsv", sep = "\t")

## ---- leave-one-cohort-out: define switching direction on 5, test on held-out ----
## Define "down" isoforms as those whose proportion is lower in tumour than
## normal IN THE TRAINING cohorts pooled; then build the score and test it on
## the held-out cohort.
cat("\n=== leave-one-cohort-out validation ===\n")
norm_samples <- smp[suf == "-11"]
props_norm <- tx_proportions(lin[kazn_rows, , drop = FALSE])
## tumour vs normal mean proportion difference per transcript (pooled training)
loco <- list()
for (hold_ct in names(cohorts)) {
  train_cts <- setdiff(names(cohorts), hold_ct)
  train_tum <- unlist(lapply(train_cts, function(ct)
    tum_samples[dis_of == ct]))
  train_tum <- intersect(train_tum, colnames(props))
  if (length(train_tum) < 50) { loco[[length(loco)+1]] <- data.table(
    held_out = cohorts[[hold_ct]], n_train = length(train_tum),
    lrt_p = NA_real_, delta_aic = NA_real_, delta_cindex = NA_real_); next }
  ## direction from training tumours only (not the held-out cohort)
  d <- rowMeans(props[, train_tum, drop=FALSE]) -
       rowMeans(props[, norm_samples, drop=FALSE])
  down_tx <- names(sort(d)[1:2]); up_tx <- names(sort(d, decreasing=TRUE)[1:2])
  dr <- which(props_base %in% down_tx); ur <- which(props_base %in% up_tx)
  score <- log2((colSums(props[dr, , drop=FALSE]) + 1e-6) /
                  (colSums(props[ur, , drop=FALSE]) + 1e-6))
  ## test on held-out cohort (align by sample name)
  ct_samples <- names(dis_of)[dis_of == hold_ct]
  ct_samples <- ct_samples[!is.na(sv$OS) & !is.na(sv$OS.time)]
  pat <- substr(ct_samples, 1, 12)
  svidx <- match(pat, surv$`_PATIENT`)
  ok <- !is.na(svidx) & !is.na(surv$OS.time[svidx]) & surv$OS.time[svidx] > 0
  ct_samples <- ct_samples[ok]; svidx <- svidx[ok]
  if (length(ct_samples) < 30) { loco[[length(loco)+1]] <- data.table(
    held_out = cohorts[[hold_ct]], n_train = length(train_tum),
    lrt_p = NA_real_, delta_aic = NA_real_, delta_cindex = NA_real_); next }
  time <- surv$OS.time[svidx]
  status <- ifelse(surv$OS[svidx] %in% c("Dead","1","TRUE","Deceased"), 1L, 0L)
  expr <- gene_log[match(ct_samples, colnames(lin))]
  score_ho <- score[match(ct_samples, names(score))]
  fit <- survival_increment(expr, score_ho, time, status)
  loco[[length(loco)+1]] <- data.table(
    held_out = cohorts[[hold_ct]], n_train = length(train_tum),
    n_test = length(ct_samples), lrt_p = fit$lrt_p,
    delta_aic = fit$delta_aic, delta_cindex = fit$delta_cindex)
  cat(hold_ct, "held-out lrt_p =", signif(fit$lrt_p, 3), "\n")
}
L <- rbindlist(loco)
L[, lrt_p := round(lrt_p, 4)]
print(L)
fwrite(L, "D:/maxim/TranscriptRatio/benchmarks/loco_validation.tsv", sep = "\t")
cat("\nP2-5 (pre-specified rules + LOCO) DONE\n")
