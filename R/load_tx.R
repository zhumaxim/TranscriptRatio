#' Transcript-level matrix loading and extraction
#'
#' Memory-safe reading of large transcript-level TPM matrices, including
#' the 16 GB Xena `TcgaTargetGtex_rsem_isoform_tpm` file, plus helpers to
#' extract gene submatrices by transcript ID list.
#'
#' @name load_tx
NULL

#' Read a transcript-level matrix (transcripts x samples).
#'
#' Handles TSV input. For very large files use
#' \code{\link{extract_gene_block}} instead of reading the whole matrix.
#'
#' @param path Path to a matrix file. First column = transcript IDs,
#'   first row = sample barcodes.
#' @param sep Field separator (default "\t"; use "," for CSV files).
#' @param ... Passed to \code{data.table::fread}.
#' @return Numeric matrix, transcripts x samples (raw values as in file).
#' @export
read_tx_matrix <- function(path, sep = "\t", ...) {
  dt <- data.table::fread(path, sep = sep, header = TRUE,
                          check.names = FALSE, data.table = FALSE, ...)
  ids <- as.character(dt[[1L]])
  m <- as.matrix(dt[, -1, drop = FALSE])
  rownames(m) <- ids
  storage.mode(m) <- "double"
  m
}

#' Extract a gene's transcript block from a huge row-major TPM matrix.
#'
#' The Xena TcgaTargetGtex RSEM isoform TPM matrix has one row per
#' transcript (ENST...) and ~60k sample columns. Scanning is streaming
#' (chunked line reads) so memory stays flat regardless of file size; the
#' returned block is small (tens of rows).
#'
#' @param path Path to the matrix file (plain TSV).
#' @param transcript_ids Character vector of ENST IDs (with or without
#'   version suffix). Matching ignores the version suffix.
#' @param sample_ids Optional character vector of sample barcodes to keep
#'   (e.g. one cohort's samples). NULL keeps all.
#' @param chunk_rows Integer, lines read per chunk (default 2e5).
#' @return Numeric matrix, transcripts x samples (raw TPM scale).
#' @export
extract_gene_block <- function(path, transcript_ids,
                               sample_ids = NULL,
                               chunk_rows = 2e5) {
  con <- file(path, open = "rt")
  on.exit(close(con), add = TRUE)

  ## --- header: sample barcodes ---
  header <- strsplit(readLines(con, n = 1L, warn = FALSE), "\t",
                     fixed = TRUE)[[1L]]
  samples_all <- header[-1L]
  col_sel <- if (is.null(sample_ids)) {
    seq_along(samples_all) + 1L
  } else {
    keep <- which(samples_all %in% sample_ids)
    if (!length(keep)) stop("None of the requested sample IDs found in header.")
    keep + 1L
  }
  samples <- samples_all[col_sel - 1L]

  ## --- normalize targets (strip Ensembl version suffix) ---
  target <- unique(sub("\\..*$", "", transcript_ids))

  ids_found <- character(0)
  rows <- vector("list", 64L)
  n_rows <- 0L

  repeat {
    chunk <- readLines(con, n = chunk_rows, warn = FALSE)
    if (!length(chunk)) break

    for (line in chunk) {
      fields <- strsplit(line, "\t", fixed = TRUE, useBytes = TRUE)[[1L]]
      tid <- fields[1L]
      if (sub("\\..*$", "", tid) %in% target) {
        n_rows <- n_rows + 1L
        ids_found <- c(ids_found, tid)
        rows[[n_rows]] <- as.numeric(fields[col_sel])
      }
    }
    if (length(chunk) < chunk_rows) break
  }

  if (!n_rows) stop("None of the requested transcript IDs found in: ", path)
  out <- do.call(rbind, rows[seq_len(n_rows)])
  rownames(out) <- ids_found
  colnames(out) <- samples
  out
}
