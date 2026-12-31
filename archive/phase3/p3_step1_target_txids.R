## Phase 3 step 1: build target gene -> transcript ID map from GTF v23 + tx2gene
## Extract gene_name -> ENSG from GTF, then ENSG -> ENST(s) from tx2gene.
suppressMessages(library(data.table))

gtf_path  <- "D:/20261112_bak/0916/gencode.v23.annotation.gtf"
tx2g_path <- "D:/20261112_bak/0916/tx2gene_gencode_v23.tsv"

## target genes (apoptosis / EMT / isoform-switching candidates + KAZN positive control)
targets <- c("KAZN", "BCL2L1", "MCL1", "CD44", "TPM1", "BCL2L11", "MCL1",
             "SPI1", "CEBPA", "GATA2", "RUNX1", "MYC")
targets <- unique(targets)

cat("=== scanning GTF for gene_id <-> gene_name ===\n")
## stream GTF, keep only gene lines, extract gene_id and gene_name
con <- file(gtf_path, open = "rt")
gene_map <- new.env(hash = TRUE)   # ensg -> symbol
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
cat("genes in GTF:", length(ls(gene_map)), "\n")

## find target ENSGs
target_ensg <- character(0)
for (gid in ls(gene_map)) {
  if (gene_map[[gid]] %in% targets) target_ensg <- c(target_ensg, gid)
}
cat("target ENSGs found:", length(target_ensg), "\n")
print(data.table(ensg = target_ensg,
                 symbol = vapply(target_ensg, function(g) gene_map[[g]], "")))

## tx2gene: ENST -> ENSG (strip versions)
tx2g <- fread(tx2g_path, header = FALSE, sep = "\t",
              col.names = c("enst", "ensg"))
tx2g$enst <- sub("\\..*$", "", tx2g$enst)
tx2g$ensg <- sub("\\..*$", "", tx2g$ensg)

## map target ENSG -> ENST list
target_base <- sub("\\..*$", "", target_ensg)
sel <- tx2g[ensg %in% target_base]
cat("\n=== target transcripts ===\n")
print(sel[, .N, by = ensg])
fwrite(sel, "D:/maxim/TranscriptRatio/phase3_target_txids.tsv", sep = "\t")
cat("\nsaved phase3_target_txids.tsv, n transcripts:", nrow(sel), "\n")
