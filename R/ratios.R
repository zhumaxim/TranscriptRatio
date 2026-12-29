#' Composition-aware transcript ratio computation and testing
#'
#' Core statistics of TranscriptRatio: within-gene transcript proportions,
#' centred log-ratio (CLR) transform, and moderated testing of proportion
#' differences between groups.
#'
#' @name ratios
NULL

#' Convert a transcript x sample TPM matrix to within-sample proportions.
#'
#' @param mat Numeric matrix, transcripts x samples (TPM or any positive
#'   intensity scale, per-gene block).
#' @param pseudo Numeric, pseudocount added before proportioning (default
#'   0.01, TPM scale). Prevents division by zero for silent transcripts.
#' @return Numeric matrix of proportions (columns sum to 1).
#' @export
tx_proportions <- function(mat, pseudo = 0.01) {
  stopifnot(is.numeric(mat))
  x <- pmax(mat, 0) + pseudo
  cs <- matrixStats::colSums2(x)          # per-sample totals
  cs[cs == 0] <- 1                        # avoid div-by-zero
  p <- sweep(x, 2L, cs, FUN = "/")       # column-wise division
  rownames(p) <- rownames(mat)
  colnames(p) <- colnames(mat)
  p
}

#' Centre log-ratio (CLR) transform of proportions.
#'
#' clr(x)_i = log(x_i) - mean(log(x)) within each sample column.
#' Zero/pseudo-small entries are floored at \code{floor}.
#'
#' @param props Numeric matrix of proportions (columns sum to 1).
#' @param floor Numeric, minimum proportion value before log (default 1e-6).
#' @return Numeric matrix, same shape as \code{props}.
#' @export
clr_transform <- function(props, floor = 1e-6) {
  p <- pmax(props, floor)
  lg <- log(p)
  out <- sweep(lg, 2L, matrixStats::colMeans2(lg), FUN = "-")
  rownames(out) <- rownames(props)
  colnames(out) <- colnames(props)
  out
}

#' Moderated test of transcript proportion differences between groups.
#'
#' Pipeline: proportions -> CLR -> per-transcript linear model on CLR
#' values (limma eBayes shrinkage). The CLR removes the gene-level total,
#' so significance reflects *proportion reprogramming* rather than total
#' expression change.
#'
#' @param mat Numeric matrix, transcripts x samples. May be a single gene's
#'   block, or a multi-gene matrix whose row names encode the gene (see
#'   \code{gene_of_tx}).
#' @param groups Factor/character vector, length ncol(mat). Reference level
#'   is the first level of \code{groups}.
#' @param gene_of_tx Optional character/integer vector of gene IDs, length
#'   nrow(mat). If NULL, every row is treated as one gene (single-gene block).
#'   Proportions and CLR are computed \emph{within each gene}, so a multi-gene
#'   matrix is analysed as independent gene blocks and results are combined.
#' @param pseudo Numeric, pseudocount for \code{\link{tx_proportions}}.
#' @param floor Numeric, floor for \code{\link{clr_transform}}.
#' @param trend Logical, use limma trend=TRUE (default TRUE, appropriate
#'   for variance-mean dependence in log-ratios).
#' @param design Optional model matrix (samples x p). When supplied, it
#'   replaces the default one-factor design \code{~ groups}; the tested
#'   coefficient is the last column (renamed \code{GroupB}), so paired or
#'   blocking designs such as \code{model.matrix(~ patient + tissue)} are
#'   supported. When NULL (default), the design is the two-level group
#'   contrast, identical to all analyses reported up to v0.5.
#' @return data.table with columns: transcript, gene, logFC (mean CLR difference),
#'   t, P.Value, adj.P.Val, B, mean_prop_case, mean_prop_ctrl.
#' @export
ratio_diff_test <- function(mat, groups, gene_of_tx = NULL,
                            pseudo = 0.01, floor = 1e-6, trend = TRUE,
                            design = NULL) {
  groups <- as.factor(groups)
  if (nlevels(groups) != 2L) {
    stop("ratio_diff_test currently supports exactly two groups; got ",
         nlevels(groups), ".")
  }
  if (is.null(gene_of_tx)) gene_of_tx <- rep("G1", nrow(mat))
  gene_of_tx <- as.character(gene_of_tx)
  stopifnot(length(gene_of_tx) == nrow(mat))

  # design matrix: default two-group contrast, or user-supplied (e.g. paired)
  if (is.null(design)) {
    design <- stats::model.matrix(~ groups)
    colnames(design) <- c("Intercept", "GroupB")
  } else {
    design <- as.matrix(design)
    stopifnot(nrow(design) == ncol(mat))
    if (ncol(design) < 2L) stop("design must have at least 2 columns")
    colnames(design)[ncol(design)] <- "GroupB"   # tested coefficient
  }
  test_coef <- "GroupB"

  # analyse each gene block independently (compositional within-gene normalisation)
  parts <- lapply(split(seq_len(nrow(mat)), gene_of_tx), function(idx) {
    sub <- mat[idx, , drop = FALSE]
    gname <- gene_of_tx[idx[1L]]
    props <- tx_proportions(sub, pseudo = pseudo)
    clr <- clr_transform(props, floor = floor)
    fit <- limma::lmFit(clr, design)
    fit <- limma::eBayes(fit, trend = trend)
    tt <- limma::topTable(fit, coef = test_coef, number = Inf, sort.by = "none")
    data.table::data.table(
      transcript = rownames(tt),
      gene = gname,
      logFC = tt$logFC,
      AmeanCLR = tt$AveExpr,
      t = tt$t,
      P.Value = tt$P.Value,
      adj.P.Val = tt$adj.P.Val,
      B = tt$B,
      mean_prop_case = matrixStats::rowMeans2(
        props[, groups == levels(groups)[2], drop = FALSE]),
      mean_prop_ctrl = matrixStats::rowMeans2(
        props[, groups == levels(groups)[1], drop = FALSE])
    )
  })
  out <- data.table::rbindlist(parts, fill = TRUE)
  # restore original row order
  ord <- match(rownames(mat), out$transcript)
  out[ord]
}

#' Simple per-sample ratio for one transcript vs gene total.
#'
#' Convenience wrapper: ratio_i = TPM_i / sum(TPM). Useful for figure
#' panels (waterfall plots of switching).
#'
#' @param mat Numeric matrix, transcripts x samples.
#' @return Numeric matrix of ratios (same shape).
#' @export
tx_ratio <- function(mat) {
  tot <- matrixStats::colSums2(mat)
  tot[tot == 0] <- NA_real_
  mat / tot
}
