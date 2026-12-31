# Final h2h summary table from checkpoint (all 5 seeds, fixed arms).
out <- file("C:/Users/zhuma/.openclaw/workspace/tmp_planG_h2h_final_out.txt", "w")
w <- function(...) writeLines(paste0(...), out)
a <- readRDS("D:/maxim/work/20261222/se_build/planG_h2h_arm.rds")
w("n seeds: ", length(a), " (", paste(sapply(a, function(x) x$seed), collapse = ","), ")")
w("")
w("Per-seed detail:")
meth <- c("tr_raw", "tr_cal", "ds", "dex", "dr")
lab <- c("TranscriptRatio_raw", "TranscriptRatio_cal", "limma_diffSplice",
         "DEXSeq", "DRIMSeq")
for (r in a) {
  w("seed ", r$seed, ":")
  for (i in seq_along(meth)) {
    m <- r[[meth[i]]]
    if (is.null(m)) { w("  ", lab[i], ": MISSING"); next }
    w("  ", sprintf("%-22s", lab[i]),
      " n_tested=", m$n_tested, " n_sig=", m$n_sig,
      " power=", sprintf("%.3f", m$primary_power),
      " naiveFDR=", sprintf("%.3f", m$naive_fdr),
      " mateFDR=", sprintf("%.3f", m$mate_aware_fdr))
  }
  w("  TR null frac: ", sprintf("%.4f", r$tr_null_frac))
}
w("")
w("=== summary (median across seeds) ===")
for (i in seq_along(meth)) {
  ms <- lapply(a, function(x) x[[meth[i]]])
  ms <- ms[!sapply(ms, is.null)]
  if (!length(ms)) { w(lab[i], ": no results"); next }
  pw <- sapply(ms, function(m) m$primary_power)
  nf <- sapply(ms, function(m) m$naive_fdr)
  mf <- sapply(ms, function(m) m$mate_aware_fdr)
  ns <- sapply(ms, function(m) m$n_sig)
  nt <- sapply(ms, function(m) m$n_tested)
  w(sprintf("%s: n=%d | power med %.3f [%.3f-%.3f] | naiveFDR %.3f | mateFDR %.3f | nsig med %.0f | ntest med %.0f",
            lab[i], length(ms), median(pw), min(pw), max(pw),
            median(nf), median(mf), median(ns), median(nt)))
}
nfs <- sapply(a, function(x) x$tr_null_frac)
w(sprintf("TranscriptRatio null frac: median %.4f range [%.4f-%.4f] (n=%d)",
          median(nfs), min(nfs), max(nfs), sum(!is.na(nfs))))
w("FINAL DONE")
close(out)