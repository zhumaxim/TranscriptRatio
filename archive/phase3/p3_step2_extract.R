## Phase 3 step 2: extract target transcript blocks from 16 GB Xena matrix
## Single streaming pass; only fully parse rows whose first field matches a target.
suppressMessages({library(data.table); library(TranscriptRatio)})

mat_path <- "D:/20261112_bak/0916/tcga_rsem_isoform_tpm"
txids   <- fread("D:/maxim/TranscriptRatio/phase3_target_txids.tsv",
                 sep = "\t", header = TRUE)
targets <- unique(sub("\\..*$", "", txids$enst))
cat("target transcripts (base IDs):", length(targets), "\n")
target_set <- as.character(targets)

## open matrix
con <- file(mat_path, open = "rt")
header <- strsplit(readLines(con, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1]]
samples <- header[-1]
cat("samples:", length(samples), "\n")

## We only keep a subset of samples to keep the output manageable and focused:
## TCGA tumor (-01) and normal (-11) across all cohorts. Detect by suffix.
suf <- substr(samples, nchar(samples) - 2, nchar(samples))
keep_tumor  <- which(suf %in% c("-01"))
keep_normal <- which(suf %in% c("-11"))
cat("tumor (-01):", length(keep_tumor), " normal (-11):", length(keep_normal), "\n")
keep_col <- sort(c(keep_tumor, keep_normal)) + 1L   # +1 for sample col
keep_smp <- samples[keep_col - 1L]
cat("kept samples:", length(keep_smp), "\n")

## streaming extraction
found <- list()
n <- 0L
chunk_rows <- 5e4
repeat {
  chunk <- readLines(con, n = chunk_rows, warn = FALSE)
  if (!length(chunk)) break
  for (ln in chunk) {
    ## fast check: first field only
    tab <- character(1)
    p1 <- regexpr("\t", ln, fixed = TRUE)
    if (p1 == -1L) next
    tid <- substring(ln, 1L, p1 - 1L)
    base <- sub("\\..*$", "", tid)
    if (base %in% target_set) {
      n <- n + 1L
      vals <- as.numeric(strsplit(ln, "\t", fixed = TRUE)[[1]][keep_col])
      found[[n]] <- vals
      attr(found[[n]], "id") <- tid
    }
  }
  if (length(chunk) < chunk_rows) break
}
close(con)
cat("rows extracted:", n, "\n")

ids <- vapply(found, function(x) attr(x, "id"), "")
m <- do.call(rbind, found)
rownames(m) <- ids
colnames(m) <- keep_smp
storage.mode(m) <- "double"
cat("matrix dim:", dim(m), "\n")

## sanity: log-scale check
cat("value range:", range(m, na.rm = TRUE), "\n")
cat("any negative:", any(m < 0, na.rm = TRUE), "\n")

saveRDS(m, "D:/maxim/TranscriptRatio/phase3/phase3_target_matrix.rds")
cat("saved phase3_target_matrix.rds\n")
