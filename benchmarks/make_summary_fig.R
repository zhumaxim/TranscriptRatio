## Phase 2 benchmark summary figure (v4)
suppressMessages({library(data.table); library(ggplot2); library(grid)})
alpha <- 0.05

null_m  <- fread("D:/maxim/TranscriptRatio/benchmarks/bench_v4_null.csv")
shift_m <- fread("D:/maxim/TranscriptRatio/benchmarks/bench_v4_shift.csv")

method_colours <- c("TranscriptRatio"="#C0392B", "edgeR_QLF"="#7F8C8D",
                    "DESeq2"="#95A5A6", "DRIMSeq"="#BDC3C7", "DEXSeq_FLX"="#AAB7B8")

# Panel A: FDR on unchanged genes — NULL scenario (type-I error)
pA <- ggplot(null_m, aes(x=reorder(method, fdr_null), y=fdr_null, fill=method)) +
  geom_col(width=0.62, colour="black", linewidth=0.3) +
  geom_hline(yintercept=alpha, linetype="dashed", linewidth=0.7) +
  annotate("text", x=Inf, y=alpha, label="nominal 5%", hjust=1.1, vjust=-0.6, size=3.4) +
  scale_fill_manual(values=method_colours) +
  scale_y_continuous(labels=scales::percent, expand=c(0,0.08)) +
  labs(title="A  Type-I error on unchanged genes (STRICT-NULL)",
       subtitle="all methods calibrated near nominal 5%",
       x=NULL, y="False discovery rate") +
  theme_minimal(base_size=12) +
  theme(legend.position="none", axis.text.x=element_text(angle=18, hjust=1))

# Panel B: FDR on unchanged genes — RATIO-SHIFT scenario (the selling point)
pB <- ggplot(shift_m, aes(x=reorder(method, fdr_null), y=fdr_null, fill=method)) +
  geom_col(width=0.62, colour="black", linewidth=0.3) +
  geom_hline(yintercept=alpha, linetype="dashed", linewidth=0.7) +
  scale_fill_manual(values=method_colours) +
  scale_y_continuous(labels=scales::percent, limits=c(0,0.42), expand=c(0,0.05)) +
  labs(title="B  FDR on unchanged genes (RATIO-SHIFT)",
       subtitle="naive total-expression methods inflated (25-36%)",
       x=NULL, y="False discovery rate") +
  theme_minimal(base_size=12) +
  theme(legend.position="none", axis.text.x=element_text(angle=18, hjust=1))

# Panel C: power on actively shifted transcripts
pC <- ggplot(shift_m, aes(x=reorder(method, power_act), y=power_act, fill=method)) +
  geom_col(width=0.62, colour="black", linewidth=0.3) +
  scale_fill_manual(values=method_colours) +
  scale_y_continuous(labels=scales::percent, limits=c(0,1.05), expand=c(0,0.02)) +
  labs(title="C  Power on actively shifted transcripts (RATIO-SHIFT)",
       subtitle="TranscriptRatio 100%; DRIMSeq conservative (42%)",
       x=NULL, y="Power") +
  theme_minimal(base_size=12) +
  theme(legend.position="none", axis.text.x=element_text(angle=18, hjust=1))

library(gridExtra)
g <- grid.arrange(pA, pB, pC, ncol=3,
                  top=grid::textGrob("TranscriptRatio Phase 2 simulation benchmark  (40 genes x 6 transcripts x 10 reps)",
                                gp=gpar(fontsize=13, font=2)))
ggsave("D:/maxim/TranscriptRatio/benchmarks/benchmark_v4_summary.png", g,
       width=13, height=4.8, dpi=300)
cat("saved benchmark_v4_summary.png\n")
