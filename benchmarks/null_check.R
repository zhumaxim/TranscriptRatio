## minimal NULL check: identical mu between groups, only sampling noise
suppressMessages({library(data.table); library(TranscriptRatio); library(edgeR)})
set.seed(99)
G <- 40; K <- 6; npg <- 25; n <- 2*npg; total_tx <- G*K
gene_total <- rgamma(G, 3, 1) * 50
base_prop <- matrix(NA_real_, nrow=total_tx, ncol=G)
for (g in seq_len(G)) { p <- rgamma(K,1.5,1); p <- p/sum(p); base_prop[1:K+(g-1)*K,g] <- p }
# SAME proportions AND same gene totals for both groups -> pure null
pmat <- matrix(NA_real_, nrow=total_tx, ncol=2)
for (g in seq_len(G)) { rows <- 1:K+(g-1)*K; pmat[rows,1] <- base_prop[rows,g]; pmat[rows,2] <- base_prop[rows,g] }
lib <- round(exp(rnorm(n, log(2e6), 0.5)))
mu <- matrix(0, nrow=total_tx, ncol=n)
for (g in seq_len(G)) {
  rows <- 1:K+(g-1)*K
  mu[rows,1:npg] <- outer(pmat[rows,1]*gene_total[g], lib[1:npg])
  mu[rows,(npg+1):n] <- outer(pmat[rows,2]*gene_total[g], lib[(npg+1):n])
}
mu <- mu / max(mu) * 5e4
cnt <- matrix(rnbinom(total_tx*n, size=50, mu=as.vector(mu)), nrow=total_tx)
rownames(cnt) <- paste0("G",rep(seq_len(G),each=K),"_TX",rep(seq_len(K),times=G))
colnames(cnt) <- paste0("S",seq_len(n))
gene_of_tx <- rep(seq_len(G), each=K)
grp <- factor(c(rep("ctrl",npg),rep("case",npg)), levels=c("ctrl","case"))

cat("=== TranscriptRatio on strict null ===\n")
tr <- ratio_diff_test(cnt, grp, gene_of_tx=gene_of_tx)
cat("frac p<0.05:", mean(tr$P.Value<0.05), "\n")
cat("frac adj.P<0.05:", mean(tr$adj.P.Val<0.05), "\n")
cat("median |logFC|:", median(abs(tr$logFC)), "\n")

cat("\n=== edgeR on strict null ===\n")
y <- DGEList(counts=cnt); y <- normLibSizes(y)
design <- model.matrix(~grp); y <- estimateDisp(y, design)
fit <- glmQLFit(y, design); qlf <- glmQLFTest(fit, coef=2)
tt <- topTags(qlf, n=Inf, sort.by="none")$table
cat("frac p<0.05:", mean(tt$PValue<0.05), "\n")
cat("median |logFC|:", median(abs(tt$logFC)), "\n")
