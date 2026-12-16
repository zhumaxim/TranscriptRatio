## Empirical negative-control gene set v2 (fixed):
##  - no package dependency (was the suspected cause of the earlier 3-gene artifact)
##  - per-gene hit counts logged so missing genes are visible
##  - single header read via fread(skip=) instead of the gzfile hack
##  - streaming line-by-line scan of the 15 GB TPM matrix
suppressMessages(library(data.table))

tpm_file  <- "D:/20261112_bak/0916/tcga_rsem_isoform_tpm"
tx2gene_f <- "D:/20261112_bak/0916/tx2gene_gencode_v26.tsv"
out_rds   <- "D:/maxim/TranscriptRatio/benchmarks/negctl_random_matrix.rds"
log_f     <- "D:/maxim/TranscriptRatio/benchmarks/negctl_extract_v2.log"
logln <- function(...) { s <- paste0(..., "\n"); cat(s); cat(s, file = log_f, append = TRUE) }

if (file.exists(out_rds)) file.remove(out_rds)

## ---- sample 30 multi-transcript genes (seed fixed for reproducibility) ----
set.seed(20261216)
t2g <- fread(tx2gene_f, header = FALSE)
setnames(t2g, c("tx", "gene"))
t2g$tx_base <- sub("\\..*$", "", t2g$tx)
tx_per_gene <- t2g[, .N, by = gene]
multi <- tx_per_gene[tx_per_gene$N >= 2 & tx_per_gene$N <= 40, gene]
sample_genes <- sample(multi, 30)
target_tx <- unique(sub("\\..*$", "", t2g[gene %in% sample_genes, tx]))
logln("tx2gene rows:", nrow(t2g), "| multi genes:", length(multi),
      "| sampled:", length(sample_genes), "| target tx:", length(target_tx))

## ---- stream the 15 GB matrix, keep rows whose tx maps to a sampled gene ----
target_set <- as.character(unique(sub("\\..*$", "", target_tx)))
keep <- vector("list", 16384L); nk <- 0L
scanned <- 0L
con <- file(tpm_file, "r")
repeat {
  lines <- readLines(con, n = 20000L)
  if (length(lines) == 0) break
  scanned <- scanned + length(lines)
  rid <- sub("\t.*$", "", lines)
  hit <- which(sub("\\..*$", "", rid) %in% target_set)
  if (length(hit) > 0) {
    nk <- nk + 1L
    keep[[nk]] <- lines[hit]
  }
  if (scanned %% 2000000 == 0) {
    kept <- sum(vapply(seq_len(nk), length, 0L))
    logln("scanned", scanned, "; kept rows so far:", kept)
  }
}
close(con)
kept_rows <- unlist(keep[seq_len(nk)])
logln("scan done. rows scanned:", scanned, "; kept rows:", length(kept_rows))
if (length(kept_rows) < 30) {
  logln("ERROR: only", length(kept_rows), "rows kept - matching broken, abort")
  quit(status = 1)
}

## ---- per-gene hit counts (diagnostic) ----
rid_hit <- sub("\t.*$", "", kept_rows)
rid_base <- sub("\\..*$", "", rid_hit)
per_tx <- data.table(tx_base = rid_base, n = 1L)
per_tx <- merge(per_tx, unique(t2g[, .(tx_base, gene)]), by = "tx_base", all.x = TRUE)
per_gene <- per_tx[, .(n = sum(n)), by = gene]
setorder(per_gene, -n)
missing <- setdiff(sample_genes, per_gene$gene)
logln("per-gene hit counts:")
print(per_gene)
logln("genes with ZERO hits:", length(missing), "->", paste(missing, collapse = ", "))

## ---- assemble matrix + header in one pass ----
logln("reading header via readLines ...")
con2 <- file(tpm_file, "r")
colnames_mat <- strsplit(readLines(con2, n = 1), "\t", fixed = TRUE)[[1]][-1]
close(con2)
logln("header cols:", length(colnames_mat))
logln("fread kept rows ...")
dt <- fread(text = paste(kept_rows, collapse = "\n"), sep = "\t",
            header = FALSE, showProgress = FALSE)
if (ncol(dt) - 1L != length(colnames_mat)) {
  logln("ERROR: col mismatch dt=", ncol(dt) - 1L, " vs hdr=", length(colnames_mat))
  quit(status = 1)
}
mat <- as.matrix(dt[, -1, with = FALSE])
storage.mode(mat) <- "double"
rownames(mat) <- dt$V1
colnames(mat) <- colnames_mat
logln("matrix:", paste(dim(mat), collapse = " x "),
      "| value range (log2 scale):", paste(round(range(mat, na.rm = TRUE), 3), collapse = " .. "))

saveRDS(list(mat = mat, samples = colnames_mat, genes = sample_genes,
             per_gene = per_gene), out_rds, compress = FALSE)
logln("saved", out_rds)
logln("DONE")