## Phase 3/4: main figures
## Fig A: pan-cancer heatmap (gene x cohort, proportion reprogramming strength)
## Fig B: KAZN transcript proportions across top cohorts (Tumor vs Normal)
## Fig C: proportion vs total evidence scatter (per transcript, KAZN cohorts)
suppressMessages({library(data.table); library(ggplot2); library(TranscriptRatio)})

m <- readRDS("D:/maxim/TranscriptRatio/phase3/phase3_target_matrix.rds")
lin <- 2^m
pheno <- fread("D:/20261112_bak/0916/TCGA_phenotype_denseDataOnlyDownload.tsv",
               sep = "\t", header = TRUE)
smp <- colnames(lin)
suf <- substr(smp, nchar(smp) - 2, nchar(smp))
is_tn <- suf %in% c("-01", "-11")
ph <- pheno[match(smp[is_tn], sample), .(disease = `_primary_disease`)]
grp <- factor(ifelse(suf[is_tn] == "-01", "Tumor", "Normal"),
              levels = c("Normal", "Tumor"))
dis <- ph$disease

txids <- fread("D:/maxim/TranscriptRatio/phase3_target_txids.tsv", sep = "\t", header = TRUE)
txids$enst_base <- sub("\\..*$", "", txids$enst)
txids$ensg_base <- sub("\\..*$", "", txids$ensg)
gene_sym <- c("ENSG00000189337"="KAZN","ENSG00000143384"="MCL1",
              "ENSG00000153094"="BCL2L11","ENSG00000179348"="GATA2",
              "ENSG00000136997"="MYC","ENSG00000026508"="CD44",
              "ENSG00000066336"="SPI1","ENSG00000140416"="TPM1",
              "ENSG00000245848"="CEBPA","ENSG00000171552"="BCL2L1",
              "ENSG00000159216"="RUNX1")
tx2sym <- setNames(gene_sym[txids$ensg_base], txids$enst_base)
symbol_of <- unname(tx2sym[sub("\\..*$", "", rownames(lin))])

## short cohort labels
short_lab <- c("kidney clear cell carcinoma"="KIRC",
               "kidney papillary cell carcinoma"="KIRP",
               "kidney chromophobe"="KICH",
               "lung adenocarcinoma"="LUAD",
               "lung squamous cell carcinoma"="LUSC",
               "stomach adenocarcinoma"="STAD",
               "breast invasive carcinoma"="BRCA",
               "colon adenocarcinoma"="COAD",
               "bladder urothelial carcinoma"="BLCA",
               "prostate adenocarcinoma"="PRAD",
               "liver hepatocellular carcinoma"="LIHC",
               "thyroid carcinoma"="THCA",
               "esophageal carcinoma"="ESCA",
               "head & neck squamous cell carcinoma"="HNSC",
               "glioblastoma multiforme"="GBM",
               "uterine corpus endometrioid carcinoma"="UCEC",
               "rectum adenocarcinoma"="READ",
               "cholangiocarcinoma"="CHOL")
dis_short <- ifelse(dis %in% names(short_lab), short_lab[dis], dis)
## named lookup: sample -> short disease label & group (aligned to smp[is_tn])
samp_names <- smp[is_tn]
names(dis_short) <- samp_names
names(grp) <- samp_names

## ---------------- FIG A: pan-cancer heatmap ----------------
cg <- fread("D:/maxim/TranscriptRatio/phase3/phase3_cohort_gene_summary.tsv")
cg$disease_short <- ifelse(cg$disease %in% names(short_lab),
                           short_lab[cg$disease], cg$disease)
## keep cohorts with enough samples; order kidney + lung first
ord_coh <- c("KIRC","KIRP","KICH","LUAD","LUSC","STAD","BRCA","COAD","BLCA",
             "PRAD","LIHC","THCA","ESCA","HNSC","GBM","UCEC","READ","CHOL")
cg <- cg[disease_short %in% ord_coh]
cg$disease_short <- factor(cg$disease_short, levels = rev(ord_coh))
gene_ord <- c("KAZN","MCL1","BCL2L1","GATA2","MYC","TPM1","RUNX1","CD44",
              "BCL2L11","SPI1")
cg$symbol <- factor(cg$symbol, levels = gene_ord)

pA <- ggplot(cg, aes(x = disease_short, y = symbol,
                     fill = frac_sig, size = max_abs_logFC)) +
  geom_point(shape = 21, stroke = 0.4, colour = "grey30") +
  scale_fill_gradient2(limits = c(0, 1), low = "#FFFFCC", mid = "#FD8D3C",
                       high = "#7F0000", name = "Frac. transcripts\nFDR < 0.05") +
  scale_size_continuous(range = c(2, 9), name = "max |log2FC|\n(CLR)") +
  labs(title = "A  Pan-cancer transcript ratio reprogramming",
       subtitle = "TCGA Tumor vs Normal; bubble = fraction of transcripts significantly reprogrammed",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank())
ggsave("D:/maxim/TranscriptRatio/phase3/figA_pancancer_heatmap.png", pA,
       width = 10, height = 6.5, dpi = 300)
cat("saved figA\n")

## ---------------- FIG B: KAZN transcript proportions in top cohorts ----
focus <- c("KIRC","KIRP","KICH","LUAD","LUSC","STAD")
gi <- which(symbol_of == "KAZN")
kz <- lin[gi, , drop = FALSE]
props <- tx_proportions(kz)          # transcripts x samples, within-gene
## transpose to samples x transcripts, then manual melt
props_t <- as.data.frame(t(props))   # rows = samples, cols = transcripts
props_t$sample <- rownames(props_t)
props_df <- do.call(rbind, lapply(setdiff(names(props_t), "sample"), function(v) {
  data.frame(sample = props_t$sample, transcript = v,
             prop = props_t[[v]])
}))
props_df <- as.data.table(props_df)
props_df$disease <- unname(dis_short[props_df$sample])
props_df$group <- unname(grp[props_df$sample])
props_df <- props_df[props_df$disease %in% focus]
cat("figB rows after focus filter:", nrow(props_df), "\n")
cat("figB diseases:", paste(unique(props_df$disease), collapse = ", "), "\n")
props_df$disease <- factor(props_df$disease, levels = focus)
## order transcripts by mean proportion
props_mat <- t(as.matrix(props_t[, setdiff(names(props_t), "sample"), drop = FALSE]))
tx_ord <- names(sort(rowMeans(props_mat), decreasing = TRUE))
props_df$transcript <- factor(props_df$transcript, levels = tx_ord)
props_df$group <- factor(props_df$group, levels = c("Normal","Tumor"))

pB <- ggplot(props_df, aes(x = disease, y = prop, fill = group)) +
  geom_boxplot(outlier.size = 0.3, lwd = 0.3, position = position_dodge(0.8)) +
  facet_wrap(~ transcript, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = c("Normal" = "#9ECAE0", "Tumor" = "#C0392B")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(title = "B  KAZN transcript proportions, Tumor vs Normal (top cohorts)",
       subtitle = "Within-gene proportions (CLR-tested); encoding isoform shifts across cancers",
       x = NULL, y = "Transcript proportion", fill = NULL) +
  theme_minimal(base_size = 12) +
  theme(strip.text = element_text(size = 9),
        axis.text.x = element_text(angle = 30, hjust = 1),
        panel.grid.minor = element_blank())
ggsave("D:/maxim/TranscriptRatio/phase3/figB_kazn_cohort_proportions.png", pB,
       width = 12, height = 7, dpi = 300)
cat("saved figB\n")

## ---------------- FIG C: ratio vs total evidence ----------------
cmp <- fread("D:/maxim/TranscriptRatio/phase3/phase3_ratio_vs_total.tsv")
cmp$disease_short <- ifelse(cmp$disease %in% names(short_lab),
                            short_lab[cmp$disease], cmp$disease)
pC <- ggplot(cmp, aes(x = frac_sig.total, y = frac_sig.ratio,
                      colour = symbol, size = max_abs.ratio)) +
  geom_hline(aes(yintercept = frac_sig.total), linetype = "dashed",
             colour = "grey60", linewidth = 0.4, inherit.aes = FALSE) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey40") +
  geom_point(stroke = 0.5) +
  scale_colour_brewer(palette = "Set1", name = "Gene") +
  scale_size_continuous(range = c(2, 8), name = "max |log2FC| ratio") +
  coord_fixed(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "C  Ratio test vs total-expression test: detection fraction",
       subtitle = "Points above diagonal: proportion test detects more (ratio-driven signal)",
       x = "Fraction significant — total-expression test",
       y = "Fraction significant — ratio test (TranscriptRatio)") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())
ggsave("D:/maxim/TranscriptRatio/phase3/figC_ratio_vs_total.png", pC,
       width = 7.5, height = 7, dpi = 300)
cat("saved figC\n")

## ---------------- combined figure ----------------
library(gridExtra); library(grid)
gA <- ggplotGrob(pA); gB <- ggplotGrob(pB); gC <- ggplotGrob(pC)
g <- grid.arrange(gC, gB, ncol = 2, widths = c(1, 1.6),
                  top = grid::textGrob("TranscriptRatio: pan-cancer application (KAZN case study)",
                                       gp = gpar(fontsize = 14, font = 2)))
ggsave("D:/maxim/TranscriptRatio/phase3/figBC_combined.png", g,
       width = 14, height = 7, dpi = 300)
cat("saved figBC_combined\n")
cat("FIGURES DONE\n")
