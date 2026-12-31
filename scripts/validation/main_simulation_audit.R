# Diagnostic: does the planB simulation (verbatim construction) carry a
# detectable shift signal for ratio_diff_test? If yes, planB numbers stand.
suppressPackageStartupMessages({ library(limma); library(data.table) })
source("D:/maxim/TranscriptRatio/R/ratios.R")
out <- file("C:/Users/zhuma/.openclaw/workspace/tmp_planB_audit_out.txt", "w")
w <- function(...) writeLines(paste0(...), out)

# --- verbatim copy of tmp_planB_sim.R sim_dataset() ---
sim_dataset <- function(seed, G = 2000, n = 50L,
                        shift_frac = 0.10, lib_mean = 2e7) {
  set.seed(seed)
  n_iso <- sample(2:6, G, replace = TRUE)
  tx_id <- unlist(lapply(seq_len(G), function(g)
    paste0("G", sprintf("%05d", g), ".T", seq_len(n_iso[g]))))
  gene_of_tx <- rep(paste0("G", sprintf("%05d", seq_len(G))), n_iso)
  base <- matrix(runif(sum(n_iso)), nrow = sum(n_iso))
  base <- base / matrix(rowSums(base), nrow = nrow(base),
                        ncol = 1)  # placeholder; fix below
  props <- matrix(0, nrow = length(tx_id), ncol = n)
  k <- 0
  for (g in seq_len(G)) {
    m <- n_iso[g]
    a <- rgamma(m, shape = 2, rate = 1)
    pr <- a / sum(a)
    props[(k + 1):(k + m), ] <- matrix(pr, m, n, ncol = n)
    k <- k + m
  }
  bio <- matrix(rlnorm(length(props), 0, 0.4), nrow = nrow(props))
  props <- props * bio
  props <- props / matrix(rowSums(props), nrow = nrow(props),
                        ncol = ncol(props))
  grp <- factor(rep(c("case", "ctrl"), each = n / 2),
                levels = c("ctrl", "case"))
  shift_genes <- sample(seq_len(G), round(G * shift_frac))
  lfc_vals <- c(0.6, 1.0, 1.5)
  is_true <- rep(FALSE, length(tx_id))
  true_lfc <- rep(0, length(tx_id))
  k <- 0
  for (g in seq_len(G)) {
    m <- n_iso[g]
    if (g %in% shift_genes) {
      ti <- sample.int(m, 1)
      lfc <- sample(lfc_vals, 1)
      case_cols <- which(grp == "case")
      props[(k + ti), case_cols] <- props[(k + ti), case_cols] * 2^lfc
      for (j in case_cols) {
        col <- props[(k + 1):(k + m), j]
        props[(k + 1):(k + m), j] <- col / sum(col)
      }
      is_true[(k + 1):(k + m)][ti] <- TRUE
      true_lfc[(k + 1):(k + m)][ti] <- lfc
    }
    k <- k + m
  }
  lib <- rlnorm(n, log(lib_mean), 0.3)
  cnt <- matrix(0L, nrow = length(tx_id), ncol = n,
                dimnames = list(tx_id, NULL))
  for (j in seq_len(n)) {
    cnt[, j] <- rmultinom(1, size = round(lib[j]), prob = props[, j])
  }
  tpm <- sweep(cnt, 2, colSums(cnt), "/") * 1e6
  list(tpm = tpm, gene_of_tx = gene_of_tx, grp = grp,
       is_true = is_true, true_lfc = true_lfc, n_iso = n_iso)
}

# --- run ratio_diff_test on it, seed 1 ---
d <- sim_dataset(1)
groups_obs <- factor(as.character(d$grp), levels = c("ctrl", "case"))
r <- ratio_diff_test(d$tpm, groups_obs, gene_of_tx = d$gene_of_tx, trend = FALSE)
tx <- r$transcript
is_true <- d$is_true[match(tx, rownames(d$tpm))]
true_lfc <- d$true_lfc[match(tx, rownames(d$tpm))]
gidx <- rep(seq_len(2000), d$n_iso)
g <- gidx[match(tx, rownames(d$tpm))]
is_shift_gene <- g %in% sample(seq_len(2000), 0)  # placeholder, recompute below

# recompute shift_genes deterministically is not possible post-hoc; infer
# shift genes from true_lfc > 0 rows instead:
shift_genes_inf <- unique(g[is_true])
is_shift_gene <- g %in% shift_genes_inf

fdr <- p.adjust(r$P.Value, "BH")
sig <- !is.na(fdr) & fdr < 0.05
w("planB sim audit (seed 1, verbatim construction):")
w("  n tested: ", length(tx))
w("  n true primary: ", sum(is_true))
w("  BH sig total: ", sum(sig))
w("  primary detected: ", sum(is_true[sig]), " / ", sum(is_true))
w("  primary power (raw BH): ",
  sprintf("%.3f", sum(is_true[sig]) / sum(is_true)))
w("  primary mean CLR logFC: ", sprintf("%.3f", mean(r$logFC[is_true])),
  " (true lfc mean ", sprintf("%.3f", mean(true_lfc)), ")")
w("  other-gene mean CLR logFC: ",
  sprintf("%.3f", mean(r$logFC[!is_shift_gene])), " (expect ~0)")
w("  other-gene n sig: ", sum(sig[!is_shift_gene]), " / ", sum(!is_shift_gene))
# within-gene proportion check for 3 primaries
for (i in 1:3) {
  jj <- which(is_true)[i]
  gname <- d$gene_of_tx[match(tx[jj], rownames(d$tpm))]
  rows <- which(d$gene_of_tx == gname)
  sub <- d$tpm[rows, , drop = FALSE]
  sub <- sub / matrix(colSums(sub), nrow = nrow(sub), ncol = ncol(sub))
  ti_local <- which(rows == match(tx[jj], rownames(d$tpm)))
  w("  tx ", tx[jj], " gene ", gname,
    " within-gene prop ctrl=", sprintf("%.4f", mean(sub[ti_local, groups_obs == "ctrl"])),
    " case=", sprintf("%.4f", mean(sub[ti_local, groups_obs == "case"])))
}
w("PLANB AUDIT DONE")
close(out)