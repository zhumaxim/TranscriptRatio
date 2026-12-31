## Extract target-gene transcript rows from the 5 GB Xena expected_count matrix.
## Stream in chunks (fread skip/nrow), keep only target ENST rows, subset samples.
suppressMessages(library(data.table))

cnt_file <- "D:/maxim/work/20250906/TcgaTargetGtex_expected_count.gz"
txids    <- "D:/maxim/TranscriptRatio/phase3_target_txids.tsv"
out_rds  <- "D:/maxim/TranscriptRatio/benchmarks/real_counts_target_matrix.rds"

tx <- fread(txids)
tx$enst_base <- sub("\\..*$", "", tx$enst)
target_enst <- unique(tx$enst_base)
cat("target transcripts:", length(target_enst), "\n")

## --- read header, identify sample columns of interest ---
hdr <- strsplit(readLines(gzfile(cnt_file, "rt"), n = 1), "\t", fixed = TRUE)[[1]]
samples <- hdr[-1]
cat("total samples:", length(samples), "\n")

## keep TCGA tumor(-01)/normal(-11) + GTEx/other as-is for now; we filter later.
## For the head-to-head we want a manageable set: keep all, subset after extraction.

## --- chunked scan ---
con <- gzfile(cnt_file, "rt")
readLines(con, n = 1)  # skip header
chunk <- 20000L
keep_rows <- list()
scanned <- 0L
repeat {
  lines <- readLines(con, n = chunk)
  if (length(lines) == 0) break
  scanned <- scanned + length(lines)
  ## first field = row id
  rid <- sub("\t.*$", "", lines)
  rid_base <- sub("\\..*$", "", rid)
  hit <- which(rid_base %in% target_enst)
  if (length(hit) > 0) {
    keep_rows[[length(keep_rows) + 1L]] <- lines[hit]
  }
  if (scanned %% 200000 == 0) cat("scanned", scanned, "rows; kept", length(unlist(keep_rows)), "\n")
}
close(con)
cat("total rows scanned:", scanned, "\n")
cat("kept rows:", length(unlist(keep_rows)), "\n")

if (length(keep_rows) == 0) stop("no target rows found!")

## --- parse kept lines into a matrix ---
dt <- fread(text = paste(unlist(keep_rows), collapse = "\n"),
            sep = "\t", header = FALSE,
            col.names = c("enst", samples), showProgress = FALSE)
mat <- as.matrix(dt[, -1, with = FALSE])
storage.mode(mat) <- "double"
rownames(mat) <- sub("\\..*$", "", dt$enst)
cat("extracted matrix:", dim(mat), "\n")
cat("value range:", range(mat, na.rm = TRUE), "\n")
cat("integer-ish?", all(mat == round(mat)), "\n")

saveRDS(list(mat = mat, samples = samples), out_rds, compress = FALSE)
cat("saved", out_rds, "\n")
