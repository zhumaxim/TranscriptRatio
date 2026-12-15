## P3-7: negative-control genes (GAPDH, ACTB) — housekeeping genes not expected
## to show transcript-proportion reprogramming between tumor and normal.
## If TranscriptRatio is well calibrated, it should flag few / no significant
## transcripts here, in contrast to the 10/10 switching-candidate genes.
##
## Streams the 15 GB Xena TPM matrix once, extracts GAPDH + ACTB transcripts,
## runs ratio_diff_test (tumor -01 vs normal -11), reports FDR-level results.

suppressMessages({library(data.table); library(TranscriptRatio)})

mat_path  <- "D:/20261112_bak/0916/tcga_rsem_isoform_tpm"
gtf_path  <- "D:/20261112_bak/0916/gencode.v23.annotation.gtf"
tx2g_path <- "D:/20261112_bak/0916/tx2gene_gencode_v23.tsv"

## --- map GAPDH / ACTB -> ENSG via GTF gene lines ---
targets <- c("GAPDH", "ACTB")
cat("=== scanning GTF for", paste(targets, collapse=", "), "===\n")
con <- file(gtf_path, open = "rt")
gene_map <- new.env(hash = TRUE)
repeat {
  chunk <- readLines(con, n = 2e5, warn = FALSE)
  if (!length(chunk)) break
  gl <- grep("\tgene\t", chunk, fixed = FALSE)
  if (length(gl)) {
    for (ln in chunk[gl]) {
      f <- strsplit(ln, "\t", fixed = TRUE)[[1]]
      attrs <- f[9]
      gid <- sub('.*gene_id "([^"]+)".*', "\\1", attrs)
      gnm <- sub('.*gene_name "([^"]+)".*', "\\1", attrs)
      gene_map[[gid]] <- gnm
    }
  }
  if (length(chunk) < 2e5) break
}
close(con)
target_ensg <- character(0)
for (gid in ls(gene_map)) if (gene_map[[gid]] %in% targets) target_ensg <- c(target_ensg, gid)
cat("target ENSGs:", length(target_ensg), "\n")
print(data.table(ensg = target_ensg,
                 symbol = vapply(target_ensg, function(g) gene_map[[g]], "")))

## --- ENSG -> ENST via tx2gene ---
tx2g <- fread(tx2g_path, header = FALSE, sep = "\t",
              col.names = c("enst", "ensg"))
tx2g$enst <- sub("\\..*$", "", tx2g$enst)
tx2g$ensg <- sub("\\..*$", "", tx2g$ensg)
sel <- tx2g[ensg %in% sub("\\..*$", "", target_ensg)]
cat("target transcripts:", nrow(sel), "\n")
print(sel[, .N, by = ensg])
target_set <- as.character(unique(sel$enst))

## --- stream matrix, extract these transcripts, keep tumor/normal ---
mcon <- file(mat_path, open = "rt")
header <- strsplit(readLines(mcon, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1]]
samples <- header[-1]
suf <- substr(samples, nchar(samples) - 2, nchar(samples))
keep_tumor  <- which(suf %in% c("-01"))
keep_normal <- which(suf %in% c("-11"))
keep_col <- sort(c(keep_tumor, keep_normal)) + 1L
keep_smp <- samples[keep_col - 1L]
cat("kept samples:", length(keep_smp), " (tumor", length(keep_tumor),
    "normal", length(keep_normal), ")\n")

found <- list(); n <- 0L; chunk_rows <- 5e4
repeat {
  chunk <- readLines(mcon, n = chunk_rows, warn = FALSE)
  if (!length(chunk)) break
  for (ln in chunk) {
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
close(mcon)
cat("rows extracted:", n, "\n")
if (n == 0) { cat("NO ROWS — aborting\n"); quit(status = 1) }

ids <- vapply(found, function(x) attr(x, "id"), "")
m <- do.call(rbind, found)
rownames(m) <- ids; colnames(m) <- keep_smp
storage.mode(m) <- "double"
cat("matrix dim:", dim(m), " range:", range(m, na.rm=TRUE), "\n")

## The Xena matrix stores log2(TPM+1); ratio_diff_test expects linear TPM,
## so convert (same as phase3 step 3 / step 7b: lin <- 2^m).
m <- 2^m
cat("after 2^x conversion range:", range(m, na.rm=TRUE), "\n")

## --- gene assignment + group labels ---
## gene_of_tx must group transcripts by GENE (ENSG), not by transcript ID
gene_of_tx <- tx2g$ensg[match(sub("\\..*$","",ids), tx2g$enst)]
grp <- ifelse(grepl("-11$", keep_smp), "normal", "tumor")
grp <- factor(grp, levels = c("normal", "tumor"))
cat("tumor:", sum(grp=="tumor"), " normal:", sum(grp=="normal"), "\n")

## --- ratio test ---
res <- ratio_diff_test(m, grp, gene_of_tx = gene_of_tx)
res <- as.data.table(res)
## map transcript base ID -> ENSG (tx2g) -> symbol (gene_map env)
## gene_map keys carry version suffixes (GTF gene_id); strip to match tx2g
ensg_of <- tx2g$ensg[match(sub("\\..*$","",res$transcript), tx2g$enst)]
gene_ids <- ls(gene_map)
sym_vec <- vapply(gene_ids, function(g) gene_map[[g]], "")
names(sym_vec) <- sub("\\..*$", "", gene_ids)
res$symbol <- unname(sym_vec[ensg_of])
cat("\n=== negative-control results (GAPDH / ACTB) ===\n")
print(res[, .(n_tx = .N,
              n_sig = sum(P.Value < 0.05),
              frac_sig = mean(P.Value < 0.05),
              max_abs_logFC = max(abs(logFC))), by = symbol])
cat("\nFull per-transcript table:\n")
print(res[order(symbol, P.Value)])

fwrite(res, "D:/maxim/TranscriptRatio/benchmarks/negative_control_results.tsv", sep = "\t")
cat("\nsaved negative_control_results.tsv\n")
cat("NEGATIVE CONTROL DONE\n")
