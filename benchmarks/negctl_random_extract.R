## Empirical negative-control gene set: randomly sample multi-transcript genes
## from the 15 GB Xena TPM matrix, stream-extract their transcripts, and run
## TranscriptRatio tumour-vs-normal to see if the significant fraction is near
## nominal FDR (i.e. these genes are NOT expected to switch, so a well-calibrated
## test should report few significant transcripts).
suppressMessages({library(data.table); library(TranscriptRatio)})

tpm_file <- "D:/20261112_bak/0916/tcga_rsem_isoform_tpm"
out_rds  <- "D:/maxim/TranscriptRatio/benchmarks/negctl_random_matrix.rds"
set.seed(20261216)

## --- we need a tx->gene map to define "multi-transcript genes". Use the
## tx2gene_gencode_v26.tsv if present, else fall back to ENST prefix grouping.
tx2gene <- "D:/20261112_bak/0916/tx2gene_gencode_v26.tsv"
if (!file.exists(tx2gene)) stop("tx2gene map not found")
t2g <- fread(tx2gene, header = FALSE)
setnames(t2g, c("tx", "gene"))
t2g$tx_base <- sub("\\..*$", "", t2g$tx)
cat("tx2gene rows:", nrow(t2g), "\n")

## --- count transcripts per gene from the map (proxy for matrix composition) ---
tx_per_gene <- t2g[, .N, by = gene]
multi <- tx_per_gene[tx_per_gene$N >= 2 & tx_per_gene$N <= 40, gene]
cat("multi-transcript genes in map:", length(multi), "\n")

## --- sample 30 random genes ---
n_sample <- 30
sample_genes <- sample(multi, n_sample)
cat("sampled", n_sample, "genes\n")

## --- stream the 15 GB matrix, keep rows whose tx maps to a sampled gene ---
target_tx <- t2g[gene %in% sample_genes, tx_base]
target_set <- as.character(unique(target_tx))
cat("target transcripts to find:", length(target_set), "\n")

con <- file(tpm_file, "r")
readLines(con, n = 1)  # header
chunk <- 20000L
keep <- list()
scanned <- 0L
repeat {
  lines <- readLines(con, n = chunk)
  if (length(lines) == 0) break
  scanned <- scanned + length(lines)
  rid <- sub("\t.*$", "", lines)
  rid_base <- sub("\\..*$", "", rid)
  hit <- which(rid_base %in% target_set)
  if (length(hit) > 0) keep[[length(keep) + 1L]] <- lines[hit]
  if (scanned %% 500000 == 0) cat("scanned", scanned, "; kept", length(unlist(keep)), "\n")
}
close(con)
cat("total scanned:", scanned, "; kept:", length(unlist(keep)), "\n")
if (length(keep) == 0) stop("no rows found")

dt <- fread(text = paste(unlist(keep), collapse = "\n"), sep = "\t",
            header = FALSE, showProgress = FALSE)
hdr <- strsplit(readLines(gzfile(tpm_file, "rt"), n = 1), "\t", fixed = TRUE)[[1]]
## header may be long; rebuild colnames from first kept line is unreliable,
## so re-read header properly:
con2 <- file(tpm_file, "r"); h <- strsplit(readLines(con2, n = 1), "\t", fixed = TRUE)[[1]]; close(con2)
mat <- as.matrix(dt[, -1, with = FALSE])
storage.mode(mat) <- "double"
rownames(mat) <- sub("\\..*$", "", dt$V1)
colnames(mat) <- h[-1]
cat("extracted:", dim(mat), "\n")
cat("value range (log2 scale):", range(mat, na.rm = TRUE), "\n")

saveRDS(list(mat = mat, samples = h[-1], genes = sample_genes), out_rds, compress = FALSE)
cat("saved", out_rds, "\n")
