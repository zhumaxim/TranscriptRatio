# Full audit of planB (old global-proportion construction) across seeds 1-10:
# does within-gene shift leak through global TPM normalization into
# cross-gene differences for the CLR pipeline? Check per seed:
#   - other-gene mean CLR logFC (expect ~0)
#   - other-gene |logFC| max
#   - other-gene n significant / n other
#   - primary power (sanity)
suppressPackageStartupMessages({ library(limma); library(data.table) })
source("D:/maxim/TranscriptRatio/R/ratios.R")
out <- file("C:/Users/zhuma/.openclaw/workspace/tmp_planB_audit10_out.txt", "w")
w <- function(...) writeLines(paste0(...), out)

# --- verbatim copy of tmp_planB_sim.R sim_dataset() (old global construction) ---
sim_dataset <- function(seed, G = 2000, n = 50L,
                        shift_frac = 0.10, lib_mean = 2e7) {
  set.seed(seed)
  n_iso <- sample(2:6, G, replace = TRUE)
  tx_id <- unlist(lapply(seq_len(G), function(g)
    paste0("G", sprintf("%05d", g), ".T", seq_len(n_iso[g]))))
  gene_of_tx <- rep(paste0("G", sprintf("%05d", seq_len(G))), n_iso)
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

w("planB full audit: old global construction, seeds 1-10")
w("metric: other-gene CLR logFC (expect ~0), other-gene sig count,")
w("        primary power (sanity)")
w("")

for (s in 1:10) {
  t0 <- Sys.time()
  d <- sim_dataset(s)
  groups_obs <- factor(as.character(d$grp), levels = c("ctrl", "case"))
  r <- ratio_diff_test(d$tpm, groups_obs, gene_of_tx = d$gene_of_tx,
                       trend = FALSE)
  tx <- r$transcript
  is_true <- d$is_true[match(tx, rownames(d$tpm))]
  gidx <- rep(seq_len(2000), d$n_iso)
  g <- gidx[match(tx, rownames(d$tpm))]
  # infer shift genes from true primaries (post-hoc, deterministic within seed)
  shift_genes_inf <- unique(g[is_true])
  is_shift_gene <- g %in% shift_genes_inf

  fdr <- p.adjust(r$P.Value, "BH")
  sig <- !is.na(fdr) & fdr < 0.05

  other_lfc <- r$logFC[!is_shift_gene]
  w("seed ", s, ":")
  w("  n tested: ", length(tx), "  n sig: ", sum(sig))
  w("  primary power: ",
    sprintf("%.3f", sum(is_true[sig]) / sum(is_true)))
  w("  other-gene mean CLR logFC: ",
    sprintf("%.4f", mean(other_lfc)))
  w("  other-gene max |CLR logFC|: ",
    sprintf("%.4f", max(abs(other_lfc))))
  w("  other-gene n sig: ", sum(sig[!is_shift_gene]), " / ",
    sum(!is_shift_gene))
  w("  elapsed: ", round(difftime(Sys.time(), t0, "secs"), 1), "s")
}
w("")
w("PLANB AUDIT 10 SEEDS DONE")
close(out)