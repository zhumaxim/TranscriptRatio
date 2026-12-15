# TranscriptRatio

**Proportion-based detection and quantification of transcript switching in cancer.**

`TranscriptRatio` treats the transcript composition of a gene as a
compositional unit and tests for *proportion reprogramming* ("transcript
switching") that is decoupled from gene-level total expression change —
a regulatory layer that gene-level differential expression analysis
misses by construction.

## Core ideas

1. **Ratio extraction** — chunked, memory-safe extraction of transcript
   submatrices from multi-GB TPM matrices (e.g. Xena
   `TcgaTargetGtex_rsem_isoform_tpm`).
2. **Composition-aware testing** — centred log-ratio (CLR) transform of
   within-gene transcript proportions, then moderated t-statistics
   (limma-style) for case vs control groups.
3. **Correlation-structure clustering** — formalises the observation that
   transcripts of one gene split into co-regulated clusters with opposing
   behaviour across samples.
4. **Incremental prognostic value** — multivariable Cox models testing
   whether transcript-ratio features add survival information beyond
   gene-level expression.

## Installation

```r
# devtools::install_local("D:/maxim/TranscriptRatio")
```

## Quick start (KAZN case study)

```r
library(TranscriptRatio)

# 1. Load a transcript-level matrix (transcripts x samples, TPM scale)
mat <- read_tx_matrix("path/to/kazn_tcga_gtex_isoform.tsv")

# 2. Define groups
groups <- ifelse(grepl("-11$", colnames(mat)) | gtex_ids, "Normal", "Tumor")

# 3. Ratio test
res <- ratio_diff_test(mat, groups)
head(res)

# 4. Cluster transcript co-ratio structure
cl <- cluster_tx(mat, n_clusters = 2)

# 5. Survival increment (given expression + survival table)
```

## Status

**v0.0.9000 (prototype).** Core pipeline validated end-to-end:

- **Benchmark (Phase 2):** simulation benchmark vs edgeR-QLF, DESeq2,
  DRIMSeq, DEXSeq across active / passive / null transcript classes
  (`benchmarks/sim_benchmark_v4.R`, report in
  `benchmarks/PHASE2_BENCHMARK_REPORT.md`). Ratio testing attains high
  power on actively-switched transcripts while controlling the false-discovery
  rate on null genes.
- **Pan-cancer application (Phase 3):** TCGA Tumor-vs-Normal ratio tests
  across 18 cancer types for 11 multi-transcript genes (KAZN case study).
  KAZN shows 85–100 % transcript reprogramming in kidney (KIRC/KIRP/KICH)
  and lung (LUAD/LUSC) cohorts; a ratio-vs-total-expression contrast confirms
  the signal is proportion-driven, not total-expression-driven
  (`phase3/p3_step*.R`).

API may still change before the first CRAN-oriented release.

## Data sources

- Xena Browser: `TcgaTargetGtex_rsem_isoform_tpm` (RSEM TPM, GENCODE v23)
- Xena clinical: `TCGA_phenotype_denseDataOnlyDownload.tsv`,
  `Survival_SupplementalTable_S1_20171025_xena_sp`

## License

MIT
