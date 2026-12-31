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
5. **Empirical-null FDR calibration** — a method-agnostic post-hoc layer
   that diagnoses whether a DTU/DTE framework's null p-values are uniform
   and repairs its FDR by re-mapping observed p-values through a
   split-half empirical null (see below).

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

## Empirical-null FDR calibration

Regular BH-FDR assumes null p-values are uniform. On some DTU datasets a
framework's null is inflated, and BH then fails silently. The calibration
layer checks this and repairs it, for any framework that can be wrapped in
a function returning p-values:

```r
library(TranscriptRatio)

# `fun(idx_a, idx_b)` runs your DTU test on two pseudo-groups and returns
# named p-values. tumour_idx are the samples to split within.
res <- diagnose_and_repair(
  samples = tumour_idx,
  fun     = function(a, b) my_dtu_test(a, b),
  p_obs   = observed_pvalues,
  nsplit  = 5L
)

res$null_frac        # fraction of null p < 0.05 (nominal: 0.05)
res$verdict          # "calibrated" or "inflated"
res$n_significant    # calibrated FDR < 0.05
head(res$calibrated) # p_cal, fdr
```

Individual pieces are exported too: `null_uniformity()` (diagnostic),
`split_half_null()` (null construction), `calibrate_null()` (repair).

**Important:** run the diagnostic per dataset. Null inflation is not a
fixed property of a framework — on SRP229747 satuRn's null was inflated
(`frac < 0.05` = 0.077), while on an independent dataset the same
diagnostic returned 0.054.

## Version and archive

This repository hosts the TranscriptRatio package. The version
corresponding to the manuscript is the **final submission version**
(release tag **v1.0.0**), archived at Zenodo DOI `10.5281/zenodo.XXXXXXX`
[DOI assigned upon acceptance]. The submission files are under
`submission/` (`manuscript.md`, `Supplementary_Material.md`,
`figure1.tif`, `cover_letter.md`). Validation scripts are under
`scripts/validation/` (see Supplementary Methods SM4 of the manuscript).
Earlier validation-record outputs (Phase-2/3 benchmark and pan-cancer
artifacts, interim manuscript drafts) are kept under `archive/` for
traceability and are **not** part of the v1.0.0 release; per-transcript/
per-seed numeric products referenced by the Supplementary Material are
retained in the Zenodo archive and keep their internal file names.

## Status

**v1.0.0.** Core pipeline validated end-to-end:

- **Method validation (experiments A–G):** real-data pilot, known-truth
  simulation (clean + mis-specification arms), sample-size gradient with
  shared/crossfit null strategies, genome-wide compositional DTU
  (SRP229747), quantification-method sensitivity (Salmon vs RSEM),
  external replication (SRP432629, paired design), and head-to-head
  benchmark against diffSplice/DEXSeq/DRIMSeq. Release scripts under
  `scripts/validation/`; results and decision rules in the manuscript
  Supplementary Material (SM1–SM4, Tables S1–S21).
- **Benchmark (Phase 2, archived):** simulation benchmark vs edgeR-QLF,
  DESeq2, DRIMSeq, DEXSeq across active / passive / null transcript
  classes (`archive/benchmarks/`, report in
  `archive/benchmarks/PHASE2_BENCHMARK_REPORT.md`). Ratio testing attains
  high power on actively-switched transcripts while controlling the
  false-discovery rate on null genes.
- **Pan-cancer application (Phase 3, archived):** TCGA Tumor-vs-Normal
  ratio tests across 18 cancer types for 11 multi-transcript genes (KAZN
  case study; `archive/phase3/`). KAZN shows 85–100 % transcript
  reprogramming in kidney (KIRC/KIRP/KICH) and lung (LUAD/LUSC) cohorts;
  a ratio-vs-total-expression contrast confirms the signal is
  proportion-driven, not total-expression-driven.

## Data sources

- Xena Browser: `TcgaTargetGtex_rsem_isoform_tpm` (RSEM TPM, GENCODE v23)
- Xena clinical: `TCGA_phenotype_denseDataOnlyDownload.tsv`,
  `Survival_SupplementalTable_S1_20171025_xena_sp`

## License

MIT
