#' Publication-oriented visuals for transcript switching.
#'
#' @name viz
NULL

# ggplot2 NSE column bindings (standard .data pronoun usage)
utils::globalVariables(c(".data"))

#' Waterfall plot of transcript ratios across samples (grouped/ordered).
#'
#' @param mat Numeric matrix, transcripts x samples (one gene).
#' @param groups Character/factor, group per sample.
#' @param order_by Optional transcript ID to order rows by its ratio.
#' @return ggplot object: stacked area / ribbon plot of per-sample ratios.
#' @export
plot_ratio_waterfall <- function(mat, groups, order_by = NULL) {
  r <- tx_ratio(mat)
  ord <- if (!is.null(order_by)) order(-r[order_by, ]) else seq_len(nrow(r))
  r <- r[ord, , drop = FALSE]
  df <- as.data.frame(t(r))
  df$sample <- factor(rownames(df), levels = rownames(df))
  df$group <- factor(groups[match(rownames(df), colnames(mat))])
  long <- tidyr_like_pivot(df)
  ggplot2::ggplot(long, ggplot2::aes(x = .data[["sample"]],
                                     y = .data[["value"]],
                                     fill = .data[["transcript"]])) +
    ggplot2::geom_area(position = "stack") +
    ggplot2::facet_grid(~ .data$group, scales = "free_x",
                        space = "free_x") +
    ggplot2::scale_fill_brewer(palette = "Set2") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::labs(x = NULL, y = "Transcript ratio", fill = "Transcript",
                  title = "Transcript ratio reprogramming") +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank())
}

#' Small helper: pivot wide ratio matrix to long format without dplyr dep.
tidyr_like_pivot <- function(df) {
  id <- setdiff(names(df), c("sample", "group"))
  out <- do.call(rbind, lapply(id, function(v) {
    data.frame(sample = df$sample, group = df$group,
               transcript = v, value = df[[v]])
  }))
  out
}

#' Heatmap of transcript x transcript CLR correlation with cluster bars.
#'
#' @param cl Output of \code{\link{cluster_tx}}.
#' @return ggplot object.
#' @export
plot_cluster_heatmap <- function(cl) {
  cm <- cl$corr
  cl_vec <- cl$cluster
  o <- order(cl_vec)
  cm <- cm[o, o, drop = FALSE]
  df <- as.data.frame(as.table(cm))
  names(df) <- c("tx1", "tx2", "r")
  ggplot2::ggplot(df, ggplot2::aes(x = .data[["tx1"]],
                                   y = .data[["tx2"]],
                                   fill = .data[["r"]])) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(limits = c(-1, 1),
                                  low = "#2166AC", mid = "white",
                                  high = "#B2182B") +
    ggplot2::coord_fixed() +
    ggplot2::theme_minimal() +
    ggplot2::labs(x = NULL, y = NULL,
                  title = "Transcript CLR correlation (clustered)")
}
