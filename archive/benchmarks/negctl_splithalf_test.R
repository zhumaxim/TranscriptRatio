## Within-tumour split-half calibration control (constructive null).
## Random-gene tumour-vs-normal is NOT a valid null: real tumours undergo
## genuine transcript-usage reprogramming (79% significant, mostly tiny
## |logFC|). A proper empirical null keeps the same samples/tissue and splits
## tumours (-01) randomly into two halves -> no true group difference, so a
## well-calibrated test should report ~nominal FDR (5%).
suppressMessages({library(data.table); library(TranscriptRatio)})

inp <- "D:/maxim/TranscriptRatio/benchmarks/negctl_random_matrix.rds"
out_tsv <- "D:/maxim/TranscriptRatio/benchmarks/negctl_splithalf_results.tsv"
obj <- readRDS(inp)
mat <- obj$mat; samples <- obj$samples
cat("matrix:", paste(dim(mat), collapse=" x "), "\n")

lin <- 2^mat; rm(mat)
tot <- colSums(lin)
keep_smp <- tot > 0
lin <- lin[, keep_smp, drop=FALSE]; samples <- samples[keep_smp]

## tumour (-01) only
suf <- substr(samples, nchar(samples)-2, nchar(samples))
is_tum <- startsWith(samples, "TCGA-") & suf == "-01"
lin <- lin[, is_tum, drop=FALSE]; samples <- samples[is_tum]
cat("tumour samples:", ncol(lin), "\n")

## random split into two halves (constructive null: no true difference)
set.seed(20261216)
half <- sample(rep(c("A","B"), length.out = ncol(lin)))
cat("half A:", sum(half=="A"), " half B:", sum(half=="B"), "\n")
grp <- factor(half, levels = c("A","B"))

## gene assignment
t2g <- fread("D:/20261112_bak/0916/tx2gene_gencode_v26.tsv", header=FALSE)
setnames(t2g, c("tx","gene")); t2g$tx_base <- sub("\\..*$", "", t2g$tx)
rn_base <- sub("\\..*$", "", rownames(lin))
gene_of <- t2g$gene[match(rn_base, t2g$tx_base)]
cat("rows matched:", sum(!is.na(gene_of)), "/", length(rn_base), "\n")

## per-gene TR test
all_res <- list()
for (g in unique(gene_of)) {
  idx <- which(gene_of == g)
  if (length(idx) < 2) next
  sub <- lin[idx, , drop=FALSE]
  lz <- colSums(sub)
  if (any(lz == 0)) {
    k2 <- lz > 0; sub <- sub[, k2, drop=FALSE]; grp2 <- grp[k2]
  } else grp2 <- grp
  tr <- try(ratio_diff_test(sub, grp2), silent=TRUE)
  if (!inherits(tr, "try-error")) {
    tr <- as.data.table(tr)
    tr[, gene := g]
    all_res[[length(all_res)+1L]] <- tr
  }
}
res <- rbindlist(all_res, fill=TRUE)
cat("\n=== total tested transcripts:", nrow(res), "===\n")

res[, adjP := p.adjust(P.Value, method="BH"), by=gene]
cat("OVERALL frac p<0.05:", round(mean(res$P.Value < 0.05), 4), "\n")
cat("OVERALL frac BH-FDR<0.05:", round(mean(res$adjP < 0.05), 4), "\n")
cat("|logFC| median:", round(median(abs(res$logFC)), 4),
    "| 95th pct:", round(quantile(abs(res$logFC), 0.95), 4), "\n")
cat("genes with >=1 FDR-sig tx:", sum(res[, .(s=any(adjP<0.05)), by=gene]$s),
    "/", uniqueN(res$gene), "\n")

fwrite(res, out_tsv, sep="\t")
cat("saved", out_tsv, "\n")
cat("SPLIT-HALF CALIBRATION DONE\n")