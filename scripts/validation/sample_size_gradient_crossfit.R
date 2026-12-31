# Plan-C work item C (part 2): crossfit arm only, with the fixed
# per-fold truth alignment. Shared-arm results are already on file.
suppressPackageStartupMessages({
  library(limma); library(data.table)
})
source("C:/Users/zhuma/.openclaw/workspace/tmp_planC_sim.R")  # defs only

OUT <- "D:/maxim/work/20261222/se_build"
sizes <- c(25L, 50L)
rows <- list()
cat("[crossfit arm, fixed labels] ...\n")
for (n in sizes) {
  res <- lapply(1:5, function(s) run_crossfit(s, n))
  rows[[length(rows) + 1]] <- summarise(res, "crossfit", n)
  cat("   n =", n, "done\n")
}
tab <- rbindlist(rows)
fwrite(tab, file.path(OUT, "planC_sim_crossfit_fixed.tsv"), sep = "\t")
cat("\n=== summary ===\n")
print(tab)
cat("\n[done]\n")