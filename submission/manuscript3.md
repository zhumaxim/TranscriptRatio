---
title: "TranscriptRatio: a compositional workflow for differential transcript usage and design-aware empirical-null assessment"
author:
  - "[Author names]"
date: "2026-12-31"
---

## Abstract

**Background:** Gene-level differential expression analysis can overlook changes in transcript usage when the relative abundances of transcripts within a gene change without a corresponding change in total gene expression. Existing differential transcript usage (DTU) methods provide established solutions, but practical analysis also requires attention to the compositional nature of transcript proportions and the calibration of statistical tests under specific sample designs.

**Results:** We present TranscriptRatio, an integrated workflow for compositional DTU analysis and design-aware empirical-null assessment. TranscriptRatio computes within-gene transcript proportions directly from transcript TPM matrices, applies centered log-ratio (CLR) transformation, and uses empirical Bayes moderated t-statistics to identify differential transcript usage. It further incorporates split-half empirical-null assessment to examine null p-value behavior and evaluate whether empirical calibration is warranted for a given dataset and analysis design. Simulations with known ground truth show that the workflow maintains controlled false discovery behavior under the tested conditions while retaining sensitivity to transcript-usage changes. Comparisons between shared-sample and cross-fitted null estimation demonstrate that empirical-null stability depends on sample size: cross-fitting reduces sample reuse but can become unstable when the resulting holdout subsets are too small. The workflow also provides ratio-correlation clustering, optional downstream survival analysis, and streaming extraction of gene blocks from large transcript matrices. A corrected comparison with the limma diffSplice workflow characterizes TranscriptRatio as a complementary approach rather than demonstrating general statistical superiority.

**Conclusions:** TranscriptRatio provides a practical compositional framework for transcript-usage analysis from TPM-scale data, integrating differential testing with empirical-null diagnostics that account for sample-design constraints. Its emphasis on explicit calibration assessment and the limitations of finite-sample null estimation supports more transparent interpretation of transcript-level findings.

**Availability:** <https://github.com/zhumaxim/TranscriptRatio>; Zenodo DOI [TODO: assign upon acceptance].

## 1. Introduction

The canonical unit of RNA-seq differential expression analysis is the gene. However, a single gene can produce multiple transcripts whose relative abundances vary across tissues, developmental stages, and disease states. Changes in transcript usage may occur even when the total expression of the corresponding gene remains largely unchanged. Such changes can therefore be overlooked by gene-level differential expression analysis, despite their potential functional consequences. Differential transcript usage (DTU) has consequently become an important complementary perspective for studying transcriptional regulation, including the molecular changes associated with cancer.

Existing approaches to transcript-level analysis address this problem through several statistical frameworks. Count-based DTU methods, including DEXSeq, DRIMSeq, and the limma diffSplice workflow, model transcript- or feature-level count information to identify changes in relative usage between conditions. These methods provide established and well-maintained solutions, but their input requirements and modelling strategies are generally tied to count-based quantification and specific feature-level data structures. In parallel, applying gene-expression methods such as edgeR or DESeq2 directly to transcript-level abundance measurements does not explicitly account for the compositional constraint within each gene. Because transcript proportions sum to one, an increase in the relative contribution of one transcript necessarily changes the relative contributions of its partners, even if their absolute abundances do not change. Consequently, tests of transcript abundance and tests of transcript usage address different statistical questions and should not be interpreted interchangeably.

Compositional data analysis provides a natural framework for representing within-gene transcript usage. Rather than treating each transcript abundance as an independent measurement, transcript proportions are considered jointly as a composition. Log-ratio transformations, such as the centered log-ratio (CLR) transformation, map these constrained proportions to a representation suitable for statistical analysis. However, the practical use of compositional methods in large-scale transcriptomic studies raises additional questions: how to integrate transcript-level proportion analysis with established differential-testing procedures; how to assess the calibration of the resulting tests under realistic sample designs; and how to distinguish genuine departures from the null distribution from variability introduced by finite-sample estimation.

Despite these established components, current DTU practice leaves four practical gaps that motivate an integrated workflow. First, existing DTU methods report discovery sets and adjusted p-values but do not report a design-specific null diagnostic: a user who obtains a BH-FDR threshold cannot tell from the output whether the nominal null behavior holds for the dataset and analysis configuration at hand. Second, the established count-based DTU methods—DEXSeq, DRIMSeq and the divided-counts diffSplice route—require raw count data and count-scale metadata; when only transcript-level TPM matrices are available, or when the original count model metadata are not readily accessible, these methods cannot be applied directly. Third, none of the widely used DTU workflows provides a calibration layer that is conditional on an empirical-null diagnostic, so a framework whose regular BH-FDR is anti-calibrated in a given dataset can be used without the user being alerted. Fourth, large pan-cancer transcript matrices (up to ~230k transcripts × ~10k samples) exceed comfortable in-memory dense representation on standard workstations, yet most DTU workflows assume the full matrix can be loaded at once. TranscriptRatio is designed around these four gaps: it takes transcript TPM matrices directly, attaches a split-half empirical-null diagnostic and optional calibration layer to any two-group test, and processes matrices in gene blocks with a streaming path.

Here we introduce TranscriptRatio, an integrated workflow for compositional differential transcript usage analysis with design-aware empirical-null assessment. TranscriptRatio computes within-gene transcript proportions directly from transcript TPM matrices, applies CLR transformation, and uses empirical Bayes moderated t-statistics to identify condition-associated changes in transcript usage. The statistical components are established methods rather than a newly derived test statistic: the contribution lies in their integration into a practical workflow, together with procedures for evaluating the behavior of the resulting tests under the sample design being analyzed.

An important component of this workflow is an empirical-null assessment based on within-condition split-half comparisons. By comparing samples drawn from the same biological condition, this procedure constructs pseudo-contrasts in which systematic condition effects are not expected, providing an empirical reference for examining the observed test-statistic and p-value distributions. The resulting assessment can be used to determine whether the nominal null behavior is consistent with the data and analysis configuration, and to evaluate whether empirical calibration is warranted. We further investigate how the construction of the empirical null affects its stability by comparing a shared-sample split-half strategy with a cross-fitted alternative. These comparisons show that the practical performance of empirical-null estimation depends on the number of samples available for null estimation: cross-fitting can reduce sample reuse, but its additional partitioning can make null estimation unstable in smaller cohorts. We therefore treat the choice of null-estimation strategy as a sample-design consideration rather than assuming that cross-fitting is universally preferable.

We evaluate TranscriptRatio using simulations with known ground truth and real RNA-seq datasets. The simulations assess differential-usage performance, empirical-null behavior, false discovery proportions, and statistical power across different sample sizes and null fractions. They also examine the effects of variance heterogeneity and the distinction between directly perturbed transcripts and their compositional partners, whose proportions may change as a consequence of within-gene re-normalization. Comparisons with established abundance-based and usage-based methods, including a corrected head-to-head evaluation of the limma diffSplice workflow, are used to characterize the operating behavior of TranscriptRatio rather than to claim general superiority over existing methods. In real-data applications, empirical-null diagnostics provide a dataset- and design-specific assessment of calibration; they are not treated as proof of universal false discovery rate control.

Beyond differential testing and empirical-null assessment, TranscriptRatio includes ratio-correlation clustering to identify groups of transcripts with related usage patterns, optional downstream survival analyses, and streaming gene-block extraction for large transcript matrices. The latter enables processing of datasets containing 198,619 transcripts across 10,535 samples without requiring the entire matrix to be loaded into memory. Together, these components provide a practical framework for analyzing transcript usage from TPM-scale data while making the assumptions and sample-design dependence of statistical calibration explicit. TranscriptRatio is intended as an integrated application workflow built from established statistical methods, with its performance and limitations evaluated through controlled simulations and real-data analyses.

## 2. System and methods

### 2.1 Overview of TranscriptRatio

TranscriptRatio is an R package for differential transcript usage (DTU) analysis that operates directly on transcript-level intensity matrices (TPM or equivalent) without requiring raw read counts. The workflow has four components (Figure 1):

1. **Compositional core (Sections 2.2–2.3):** within-sample transcript proportions, a centred log-ratio (CLR) transform, and a limma moderated-t test of proportion differences between groups. Because the CLR removes the gene-level total, significance reflects proportion differences rather than total expression change.
2. **Empirical-null calibration (Sections 2.4–2.5):** a design-driven diagnostic that estimates the null distribution of the pipeline's own p-values from within-group split-half pseudo-contrasts, reports null uniformity, and optionally re-maps observed p-values through the empirical null cumulative distribution function (CDF).
3. **Ratio-correlation clustering (Section 3.4):** hierarchical clustering of transcripts by the correlation structure of their proportion ratios, to expose co-regulated isoform modules.
4. **Downstream integration:** sample-level ratio features and survival association utilities, used here strictly under pre-specified rules with leave-one-cohort-out (LOCO) validation (Section 5.6).

The package is implemented as pure R functions with no compiled code; the statistical engine is limma's empirical-Bayes moderated t framework (Ritchie et al., 2015), which is shared with the established divided-counts diffSplice route but applied here to CLR-transformed proportions computed within gene blocks.

![Overview of the TranscriptRatio workflow.](figures/figure1.tif)

**Figure 1.** Overview of the TranscriptRatio workflow. Transcript-level abundance matrices are converted into within-gene transcript proportions and analysed using CLR transformation and limma empirical-Bayes moderated t-tests. Empirical-null distributions are estimated from within-condition split-half pseudo-contrasts to assess null uniformity and, when appropriate, calibrate observed p-values using empirical-CDF remapping. Ratio-correlation clustering identifies co-varying transcript-ratio patterns independently of multiple-testing inference. Transcript-ratio features can also be used in exploratory downstream analyses, including survival association analyses.

### 2.2 Transcript proportion calculation and CLR transformation

Let $x_{ij}$ be the intensity (TPM) of transcript $i$ in sample $j$. Within each gene block $g$ (the set of transcripts sharing a gene ID), within-sample proportions are computed with a pseudocount that prevents division by zero for silent transcripts:

$$
p_{ij} = \frac{x_{ij} + \varepsilon}{\sum_{i' \in g} (x_{i'j} + \varepsilon)}, \qquad \varepsilon = 0.01 \text{ (TPM scale)}.
$$

The CLR transform centres each sample column within the gene block:

$$
z_{ij} = \log(\max(p_{ij}, \phi)) - \frac{1}{|g|}\sum_{i' \in g} \log(\max(p_{i'j}, \phi)), \qquad \phi = 10^{-6}.
$$

The pseudocount and floor were selected for stability on low-expression transcripts; a sensitivity analysis over pseudocount values is reported in Supplementary Table S21 and carried over unchanged. Effect-size magnitudes can depend on the pseudocount for transcripts near the detection limit (Discussion), while the overall discovery structure was stable across the tested range. Both transforms are implemented in `R/ratios.R` (`tx_proportions`, `clr_transform`) and operate strictly within gene blocks, so a multi-gene matrix is analysed as independent compositional units and results are combined.

### 2.3 Moderated differential transcript-usage testing

For a two-group design, CLR values are fitted per transcript with `limma::lmFit` under design `~ group`, followed by empirical-Bayes variance shrinkage (`limma::eBayes`). In the validated configuration (Supplementary Methods SM1), the intensity-dependent prior variance trend is disabled (trend = FALSE); this avoids an edge case in which `eBayes` fails to estimate the prior variance for degenerate gene blocks (constant or near-constant CLR values) and silently falls back to a default value. The edge case was observed on real data (Section 5.2) and is handled by the fallback; for production use we additionally recommend filtering gene blocks with fewer than two expressed transcripts or degenerate CLR variance. The test extracts the group coefficient ("GroupB") per transcript with `topTable`, returning log fold-change in CLR space, moderated t statistic, raw p-value, and within-gene adjusted p-value. Within-gene (per-gene-block) BH adjustment is retained as descriptive output; the calibration layer of Section 2.4 uses global pooled adjustment (Section 2.6).

### 2.4 Split-half empirical-null assessment

The empirical null exploits a design property rather than a permutation scheme: any random partition of the samples *within one group* contains no true group contrast, so the pipeline applied to such a pseudo-contrast yields p-values that should be uniform on $[0, 1]$ under a correctly specified model. Formally, `split_half_null(samples, nsplit, fun, seed)` randomly splits the samples of one group into two pseudo-groups `nsplit` times and applies a user test function $f(\text{idx}_a, \text{idx}_b)$ to each split; the pooled p-values form the empirical null. The function contract is deliberately framework-agnostic: any two-group test returning a p-value vector can be wrapped, which is what allows the same calibration layer to be applied to limma, diffSplice, swish and satuRn outputs (Section 5.2).

The diagnostic statistic is null uniformity:

$$
U = \Pr(P_{\text{null}} < \alpha), \qquad \alpha = 0.05.
$$

Under correct calibration $U \approx \alpha$; a systematic excess ($U > \alpha(1+\tau)$, default tolerance $\tau = 0.20$) flags an anti-calibrated framework whose regular BH-FDR is unreliable. The verdict ("calibrated" / "inflated") is the first output of `diagnose_and_repair`.

### 2.5 Shared-sample and cross-fitted null estimation

Two null-estimation strategies were evaluated (Section 5.3):

- **Shared-sample null** (default): the null is built from within-group split-half pseudo-contrasts of the *same* samples used in the observed contrast. It consumes no additional samples and is the configuration used throughout the validation report.
- **Cross-fitted null**: with $K = 2$ folds, the observed contrast is computed on $1 - 1/K$ of the samples while the null is built from the disjoint holdout. This removes any sample-reuse dependence between observed and null p-values at the cost of (i) reducing the observed sample size and (ii) shrinking the within-group samples available for split-half pseudo-contrasts.

The feasibility boundary is combinatorial: `split_half_null` requires at least four samples per side of a pseudo-contrast, so cross-fitting with $K = 2$ is infeasible when the per-group holdout contains fewer than four samples (i.e. $n < 16$ per group). Section 5.3 quantifies the statistical consequences; the operative recommendation derived there is to use the shared-sample null by default and reserve cross-fitting for sensitivity analyses at $n \geq 50$ per group.

### 2.6 Multiple-testing correction and performance evaluation

Observed p-values are corrected with Benjamini–Hochberg (BH) adjustment. Two granularities are reported and must not be conflated: (i) within-gene BH (per gene block), descriptive only; (ii) **global pooled BH** across all tested transcripts, which is the granularity used by the calibration layer and for all FDR claims in this paper. The empirical calibration maps each observed p-value through the null ECDF, $p^{\text{cal}} = F_{\text{null}}(p^{\text{obs}})$, and applies global BH to the calibrated values (`calibrate_null`).

Simulation performance is evaluated against known ground truth with three-way transcript labelling (Section 2.7): empirical FDR is computed on the discovery set $\{p^{\text{cal}}_{\text{BH}} < 0.05\}$ as the fraction of discoveries that are *truly null transcripts* ("other" class), and power as the fraction of true primary targets recovered. Naive two-class labelling (counting all non-target transcripts as null) is incorrect for proportion-shift designs because within-gene renormalisation genuinely changes mate transcript proportions; this was established independently by two experiments (the main simulation of Section 5.1 and the injection evaluation of Supplementary Table S15) and is enforced in all evaluation code.

### 2.7 Simulation design and ground-truth definition

The validation simulation (fixed parameters, Supplementary Methods SM2) generates $G = 2{,}000$ genes with 2–6 isoforms each and $n = 50$ samples (25 per group). Per-gene base proportions are drawn from a Dirichlet distribution (gamma shape 2, rate 1, normalised); biological noise is $\text{lognormal}(0, 0.4)$ per gene-isoform-sample; counts are multinomial with lognormal library sizes (mean $2 \times 10^7$, CV 0.3); inputs to the pipeline are TPM-normalised counts.

Ground truth: 10% of genes are "shift genes"; in each, one isoform is multiplied by $2^{\text{lfc}}$ with $\text{lfc} \in \{0.6, 1.0, 1.5\}$ drawn uniformly, in the case group only, followed by within-gene renormalisation. Transcripts are labelled in three classes: **primary** (the shifted isoform), **mate** (other isoforms of a shift gene—whose proportions genuinely change after renormalisation and whose detection is therefore correct), and **other** (transcripts of non-shift genes—the only true nulls). Empirical FDR counts only "other"-class discoveries; power counts primary-class recovery.

Two arms were run: a **clean arm** (the design above) and a **mis-specification arm** in which extra $\text{lognormal}(0, 1.2)$ noise is injected into shifted transcripts of case samples, creating variance heterogeneity not modelled by the test. Ten seeds per arm (seeds 1–10; null seeds $\text{seed} \times 1000 + \{1, 2\}$). The sample-size study (Section 5.3) reuses the same generator at $n \in \{10, 15, 25, 50\}$ per group, five seeds per cell, under both null strategies.

The head-to-head benchmark of Section 5.4 uses a related but distinct generator (per-gene multinomial splitting), which we document here to avoid protocol confusion. Each gene draws a total count from $\text{lognormal}(\log(2 \times 10^7 / G),\, 0.5)$; within-gene isoform proportions are $\text{Dirichlet}(\text{gamma shape } 2, \text{rate } 1)$ with per-sample multiplicative $\text{lognormal}(0, 0.25)$ noise, renormalised within gene, and counts are drawn by multinomial splitting of the gene total. A single isoform per shift gene is multiplied by $2^{\text{lfc}}$ in case samples with within-gene renormalization, and counts for that gene are redrawn. The earlier global-proportion construction (a single library-size multinomial over all transcripts, followed by global TPM normalisation) was not used for the benchmark: a within-gene shift perturbs the global library composition in count space, and although the perturbation is approximately uniform across the remaining genes and is absorbed by the CLR within-sample geometric-mean centering (so the induced cross-gene CLR logFC is zero), the per-gene construction makes this zero exact by construction and keeps the other-gene ground truth clean. The per-gene construction keeps gene totals independent of usage shifts and yields exactly zero mean CLR logFC on null-gene transcripts. Ground-truth classes and metrics are as above; seeds 1–5.

The earlier global-proportion construction was therefore specific to the benchmark; the global-proportion simulations of Section 5.1 retain it because an independent audit (all ten seeds) showed no detectable leakage into the CLR pipeline (mean null-gene CLR logFC 0.000 in every seed; at most four significant transcripts among ~7,200 nulls per seed), and the two designs differ in additional respects (biological-variance magnitude, count resampling after the shift) that explain the different power regimes reported in Sections 5.1 and 5.4. For the null-uniformity comparison of Section 5.4, the per-gene generator is run with the shift fraction set to zero, so that every transcript is a true null and the fraction of null p-values below 0.05 directly measures null calibration of each method under a common design.

### 2.8 Real-data analyses

Five real-data analyses are reported:

1. **SRP229747** (51 lung adenocarcinoma tumours, 49 normals; Salmon/Gibbs quantification against GENCODE v36, hand-built `SummarizedExperiment`): genome-wide compositional DTU analysis with split-half empirical null (Section 5.2). Expression filter: transcript retained if counts $\geq 1$ in $\geq 5$ samples; analysis restricted to multi-isoform genes.
2. **Quantification-method sensitivity analysis** (Section 5.2): the same pipeline, samples, annotation and null design re-run on RSEM (`--calc-ci`, GENCODE v36) quantification of the identical 100 samples, compared with the Salmon primary arm on the common transcript universe. This is a sensitivity analysis of the quantification front-end, **not** an independent external validation.
3. **External replication cohort SRP432629** (PRJNA955664; 123 lung adenocarcinoma tumours vs 123 lung-adjacent normals from 123 paired patients; independent cohort, laboratory and sequencing batch from SRP229747; Salmon quantification against GENCODE v36): the identical pipeline and null design re-run end-to-end to test transferability of the split-half diagnostic and calibration layer (Section 5.2).
4. **TCGA/GTEx pan-cancer** (UCSC Xena `TcgaTargetGtex` RSEM expected counts, GENCODE v23; 9,908 tumour (−01) vs normal samples; pre-specified candidate gene panel): ratio testing vs total-expression testing, ratio-structure clustering, and the KAZN case study (Section 5.5; details in Supplementary Tables S17 and S2b).
5. **Null-uniformity cross-framework reference** (Supplementary Table S16): limma, swish, diffSplice and satuRn null diagnostics on SRP229747, plus an external check on an independent single-cell dataset (Tasic), where the inflation did not reproduce and this negative result is reported as-is.

## 3. Algorithm

### 3.1 Compositional transformation

```text
Input:  intensity matrix X (transcripts x samples), gene assignment g(i)
For each gene block g:
    p_ij  <- (x_ij + eps) / sum_{i' in g} (x_i'j + eps)      # proportions
    z_ij  <- log(max(p_ij, phi)) - mean_{i' in g} log(max(p_i'j, phi))
```

**Output:** CLR matrix $Z$ with the same transcript and sample dimensions as $X$, interpreted within gene blocks.

The validated defaults are $\varepsilon = 0.01$ (TPM scale) and $\phi = 10^{-6}$. The transformation is strictly within-gene: gene-level totals are removed by construction, so downstream tests measure usage (proportion) changes and are orthogonal to total-expression changes.

### 3.2 Empirical-null estimation

```text
Input:  group sample indices S, nsplit, test function f(idx_a, idx_b), seed
For k in 1..nsplit:
    permute S; split into two halves A, B
    p_k <- f(A, B)                        # pseudo-contrast, no true contrast
```

**Output:** pooled null p-values $P_{\text{null}} = \bigcup_k p_k$.

The diagnostic statistic is $U = \text{mean}(P_{\text{null}} < \alpha)$; the verdict is "inflated" if $U > \alpha(1+\tau)$. Properties: (i) framework-agnostic—$f$ may wrap any two-group test; (ii) design-driven—the null inherits the framework's own variance structure and normalisation; (iii) no parametric assumption on the null distribution. Minimum sample requirement: at least 4 samples per pseudo-group side (i.e. $\geq 8$ per group for a balanced split); the cross-fitted variant additionally requires a holdout of $\geq 4$ per group (Section 2.5).

### 3.3 Optional empirical calibration

```text
Input:  observed p-values p_obs, null p-values P_null
p_cal  <- F_null(p_obs)                   # ECDF re-mapping
fdr    <- BH(p_cal)                       # global pooled adjustment
```

**Output:** calibrated p-values and FDR; features with missing null p are returned as `NA`.

Calibration is optional and conditional on the diagnostic: when $U \approx \alpha$ (framework already calibrated) the layer leaves results essentially unchanged (Sections 5.1–5.2); when $U \gg \alpha$ (e.g. an anti-calibrated quasi-binomial DTU framework) it repairs FDR control without touching the test statistic. The calibration layer is a post-hoc transformation of p-values; it is not a test and carries no additional multiplicity burden beyond the BH step.

### 3.4 Ratio-correlation clustering

Transcript-level ratio features (transcript proportion within gene, or CLR values) are correlated across samples; transcripts are clustered by $1 - \text{Pearson correlation}$ of their ratio profiles (hierarchical clustering, average linkage), exposing co-regulated isoform modules within and across genes. The module structure is used descriptively and is not part of the FDR-calibrated inference path; no statistical claim attaches to cluster membership.

## 4. Implementation

### 4.1 R package architecture

The package (TranscriptRatio, pure R, no compiled code) is organised as follows (Table 1):

**Table 1.** Organization and functions of the TranscriptRatio R package modules.

| File | Role |
|---|---|
| `R/load_tx.R` | transcript/length loading and gene mapping (TxDb or table) |
| `R/ratios.R` | `tx_proportions`, `clr_transform`, `ratio_diff_test`, `tx_ratio` |
| `R/calibrate_null.R` | `null_uniformity`, `split_half_null`, `calibrate_null`, `diagnose_and_repair` |
| `R/cluster_tx.R` | ratio-correlation clustering |
| `R/survival.R` | ratio features and nested Cox survival utilities |
| `R/viz.R` | waterfall/heatmap/cluster figure generators |
| `tests/testthat/` | 50 assertions across `test-core.R` (22) and `test-calibrate_null.R` (28) |

The calibration module was added in response to the cross-framework anti-calibration finding (Supplementary Table S16) and its four functions carry the same unit tests; the full test suite is green as of commit `32225b0`. Roxygen-generated documentation is pending (the package currently ships hand-written `NAMESPACE`/`DESCRIPTION`); `R CMD check` has not yet been run [TODO: run `R CMD check` before submission and report the result].

### 4.2 Large-matrix streaming

Transcript-level matrices for pan-cancer cohorts (up to ~230k transcripts × ~10k samples in the Xena TCGA/GTEx release) exceed comfortable in-memory dense representation on standard workstations. The pipeline therefore processes matrices in transcript blocks: gene-block grouping is computed once from the gene mapping, and proportion/CLR/testing steps are applied block-wise with results concatenated. The validation analyses in this paper (SRP229747: 231,288 × 100; TCGA panel extraction) used this streaming path; peak memory for the genome-wide SRP229747 analysis was within a 64 GB workstation budget.

### 4.3 Computational requirements and availability

Wall-clock on the validation machine (Intel workstation, 64 GB RAM, R 4.6.1, limma 3.68.5): the genome-wide SRP229747 observed contrast (143,542 transcripts / 19,729 gene blocks) takes approximately 57–60 min, dominated by the per-gene-block `lmFit` + `eBayes` loop; each split-half null arm (3 pseudo-contrasts) approximately 3 min; matrix construction from 100 Salmon or RSEM quantification directories approximately 9–16 min. A full two-quantifier sensitivity run (both observed arms + both null arms + metrics) completes in approximately 2.3 h.

An earlier figure of "approximately 16 min" referred to the pilot scale (≈3,000 multi-isoform genes / 22,324 transcripts), not the genome-wide run; the genome-wide observed contrast alone is the 57–60 min step above. The 16 min value is a scale-consistent reconstruction (block ratio ≈1:6.6 against the 57–60 min genome-wide observed contrast) rather than a directly logged measurement: the pilot script was not instrumented for timing, and no pilot wall-clock was recorded in the validation report. It is reported here only to explain the origin of the earlier figure and should not be read as a measured benchmark.

The package is released on GitHub (<https://github.com/zhumaxim/TranscriptRatio>) under version tag v1.0.0 (latest validated commit a68ed63), with a Zenodo archive at DOI [TODO: assign upon acceptance; replace with the actual DOI once assigned].

## 5. Results

### 5.1 Simulation performance under known truth

The Section 5.1 results are from the global-proportion construction (Section 2.7), which differs from the per-gene construction used in the Section 5.4 head-to-head benchmark in biological variance and in whether counts are redrawn after the shift; the two sections therefore characterise the pipeline at different operating points and should not be read as inconsistent (see the note at the end of Section 2.7).

Under the clean-arm design (Section 2.7; 10 seeds), the CLR + moderated-t pipeline with the empirical-null calibration layer controlled FDR at or near nominal levels. Mate-aware empirical FDR (fraction of FDR < 0.05 discoveries that are truly null "other"-class transcripts) is summarised in Table 2.

**Table 2.** Performance of empirical-null calibration in the known-truth simulation (clean arm; 10 seeds).

| Metric | Raw global BH | Calibrated global BH |
|---|---|---|
| Median mate-aware empirical FDR | 0.020 | 0.020 |
| Range | 0.000–0.028 | 0.000–0.071 |
| Seeds with FDR ≤ 0.046 | 10/10 | 9/10 |
| Median primary-target power | 0.520 | 0.535 |

Power did not decrease under calibration (median 0.535 calibrated vs 0.520 raw). The single outlier seed (seed 6, calibrated FDR 0.071; 12/169 discoveries null) coincided with the lowest null-uniformity rate of the cohort (0.0371), consistent with ECDF under-sampling in the lower tail at small effective null quantiles; it is reported as a limitation. In the external replication cohort (Section 5.2) the null fraction was 0.0503 with no analogous outlier behaviour, so the seed-6 mechanism did not recur on independent data.

In the mis-specification arm (extra lognormal variance injected into shifted transcripts), null uniformity was unaffected (median 0.0475, range 0.0395–0.0695): the limma empirical-Bayes shrinkage absorbed the unmodelled heterogeneity, and the calibration layer did not manufacture power (median power 0.1375 raw vs 0.1300 calibrated; the low absolute value reflects the stress-test nature of the injected variance). Full mis-specification results are reported in Supplementary Methods SM2 and Supplementary Table S3.

The lower raw mate-aware FDR in this section (0.020) relative to the Section 5.4 benchmark (0.054) reflects the larger biological variance of the global-proportion design ($\text{lognormal}(0, 0.4)$ vs $\text{lognormal}(0, 0.25)$): larger biological variance strengthens limma's empirical-Bayes shrinkage and makes the moderated test more conservative, lowering the raw mate-aware FDR. This is a property of the two designs, not a discrepancy between them.

### 5.2 Empirical-null calibration assessment

#### Real-data pilot and genome-wide analysis (SRP229747)

The split-half null was calibrated on the CLR pipeline itself (Table 3).

**Table 3.** Genome-wide differential transcript usage results in the LUAD dataset (SRP229747).

| Analysis | Null n | Median p | Fraction (p < 0.05) | Verdict |
|---|---|---|---|---|
| 3,000-gene pilot (22,324 tx) | 66,966 | 0.5031 | 0.0462 | calibrated |
| Genome-wide (152,956 tx / 20,392 genes) | 458,844 | 0.5031 | 0.0456 | calibrated |

*Table note.* The pilot row uses the ≈3,000-gene multi-isoform subset (22,324 transcripts); the genome-wide row uses the Salmon-only transcript universe. The quantifier-sensitivity analysis below restricts to the 143,542-transcript common universe, so its null n differs. Both rows are reported because they answer different questions.

The pilot and genome-wide null diagnostics agree closely: median null p-value 0.5031 in both, and the fraction below 0.05 is 0.0462 (pilot) versus 0.0456 (genome-wide). Both are judged calibrated by the prespecified criterion ($U \approx \alpha$, tolerance $\tau = 0.20$), and the close agreement supports the applicability of the split-half assessment across the tested gene sets in SRP229747. It does not establish that the same null behavior will hold in other datasets or experimental designs.

Genome-wide tumor-vs-normal contrast: 73,760 transcripts with raw p < 0.05 (48.2%); global BH significance 62,893 transcripts across 15,861 genes (raw) versus 64,836 transcripts across 16,035 genes (calibrated, +3.1% / +1.1%)—approximately 78% of expressed multi-isoform genes carry at least one DTU transcript, indicating pervasive transcript-usage reprogramming in LUAD. The calibrated and raw discovery sets overlap almost completely, as expected for an already-calibrated framework: the calibration layer's value here is diagnostic assurance, not power.

#### Cross-framework reference

The same diagnostic applied to four DTU/DTE frameworks on SRP229747: limma 0.0461, swish 0.0536, divided-counts diffSplice 0.0424, satuRn 0.0767 (54% relative excess of small null p-values in this dataset and configuration). An external check on an independent dataset (Tasic single-cell) did not reproduce inflation (pooled 0.0539); this negative result is reported as-is and motivates shipping the diagnostic with the package rather than assuming framework-specific pathologies. Whether satuRn's regular BH-FDR is anti-calibrated in other datasets should be assessed with the same diagnostic rather than assumed; Detailed swish/satuRn comparisons are in Supplementary Tables S12–S15, and four-framework null diagnostics are in Supplementary Table S16.

#### Quantification-method sensitivity analysis using RSEM

To establish that the pipeline's behaviour is a property of the statistical framework rather than of the quantification front-end, the identical analysis was re-run on RSEM (`--calc-ci`, GENCODE v36) quantification of the same 100 samples, under fully controlled conditions: same samples and grouping, same transcript annotation, same pseudocount/CLR/limma(`trend = FALSE`)/empirical-null design, same seed and split-half partitions, and the two TPM matrices never mixed. Comparison used the common transcript universe (transcripts passing the expression filter in both arms: 143,542 transcripts across 19,729 multi-isoform genes; 829 RSEM-only transcripts excluded).

**Table 4.** Sensitivity of TranscriptRatio results to transcript quantification methods.

| Metric | Salmon | RSEM |
|---|---|---|
| Null median p-value | 0.5035 | 0.5058 |
| Null fraction (p < 0.05) | 0.0458 | 0.0447 |
| Raw BH-significant transcripts | 60,676 | 59,833 |
| Calibrated BH-significant transcripts | 62,373 | 61,820 |
| Calibration-associated increase | 2.8% | 3.3% |

Both null fractions are at or below the nominal 5% level, i.e. both arms are judged calibrated without repair. Gene-level calibrated discovery: 15,633 genes (Salmon) vs 15,662 genes (RSEM). The Salmon null fraction here (0.0458, common universe) differs slightly from the Salmon-only genome-wide value in Table 3 (0.0456, full universe); the difference reflects the transcript universe, not the quantifier.

Cross-method comparison (Salmon vs RSEM on the common universe) is summarised in Table 5.

**Table 5.** Cross-method comparison (Salmon vs RSEM on the common universe).

| Cross-method comparison | Result |
|---|---|
| Transcript Jaccard index (raw) | 0.588 |
| Transcript Jaccard index (calibrated) | 0.593 |
| CLR logFC Pearson correlation (all transcripts) | 0.806 |
| CLR logFC Pearson correlation (significant subset) | 0.907 |
| Directional concordance (significant subset) | 98.6% |
| Gene Jaccard index (raw) | 0.874 |
| Gene Jaccard index (calibrated) | 0.877 |

Three findings. First, null uniformity is quantifier-invariant (0.0458 vs 0.0447, both calibrated, and consistent with the Salmon-only genome-wide value 0.0456): the split-half diagnostic does not depend on the quantification tool. Second, the calibration effect does not depend on the quantifier: the raw→calibrated increment is +2.8% (Salmon) vs +3.3% (RSEM) of significant transcripts, in the same direction and magnitude. Third, effect sizes are highly concordant but discovery lists are only partially overlapping: CLR logFC correlates at $r = 0.806$ across all transcripts and $r = 0.907$ within the significant subset, with 98.6% direction concordance, yet the significant-transcript Jaccard is 0.59 and gene-level Jaccard 0.87. Equal discovery counts therefore do not imply agreement on which transcripts are detected; the discrepancy is concentrated in low-expression and high-RTA transcripts, where the two quantifiers differ most. This motivates reporting the diagnostic and effect-size concordance alongside discovery counts, and is the reason the sensitivity analysis is framed as quantifier robustness; external replication is reported separately below.

#### External replication (SRP432629)

To test transferability of the diagnostic and calibration layer, the identical pipeline was re-run end-to-end on an independent cohort: SRP432629 (PRJNA955664), 123 lung adenocarcinoma tumours versus 123 lung-adjacent normals from 123 paired patients, quantified with Salmon against GENCODE v36 (231,288 canonical transcripts; expression filter as above yields 168,006 transcripts across 21,658 multi-isoform genes). Same pseudocount/CLR/limma(`trend = FALSE`) design, same tumor-internal split-half null (`nsplit = 3`, seed 20261226), same global pooled BH and ECDF calibration. Results are given in Table 6.

**Table 6.** External replication on SRP432629 versus the primary cohort (SRP229747).

| Metric | SRP432629 (external) | SRP229747 (primary) |
|---|---|---|
| Null median p-value | 0.4922 | 0.5031 |
| Null fraction (p < 0.05) | 0.0503 | 0.0456 |
| Null verdict | calibrated | calibrated |
| Null n | 504,006 | 458,844 |
| Raw BH-significant transcripts | 32,649 | 62,893 |
| Calibrated BH-significant transcripts | 33,074 | 64,836 |
| Calibration-associated increase (tx) | +1.3% | +3.1% |
| Genes with ≥ 1 calibrated DTU transcript | 57.4% | ≈78% |

*Table note.* Counts are on each cohort's full transcript universe. Cross-cohort discovery overlap on the common universe (146,866 transcripts) is reported in the text below.

The null fraction on the external cohort (0.0503) sits at the nominal 5% level and is judged calibrated, reproducing the primary-cohort value (0.0456): the split-half diagnostic and the calibration layer transfer to an independent cohort, laboratory and sequencing batch, and are not properties of SRP229747. The calibration increment is smaller on the external cohort (+1.3% vs +3.1% of significant transcripts; raw and calibrated discovery sets overlap at Jaccard 0.987), consistent with the position that on an already-calibrated framework the layer's value is diagnostic assurance rather than power. Biological magnitude is comparable: 57.4% of expressed multi-isoform genes carry at least one calibrated DTU transcript. Cross-cohort power comparisons are not claimed: the paired design (123 matched patients) and the field-cancerization effect in lung-adjacent normals make the tumour–normal effect structure of the two cohorts non-identical.

**Cross-cohort discovery overlap (descriptive).** To complement the diagnostic replication, we compared the calibrated discovery sets of the two cohorts on the common transcript universe (146,866 transcripts passing the expression filter in both cohorts; the calibrated significant sets on this universe are 62,989 for SRP229747 and 30,053 for SRP432629—smaller than the full-universe counts in Table 6, 64,836 and 33,074, because the common universe excludes transcripts not expressed in both cohorts). The two sets overlapped in 15,468 transcripts, giving a transcript-level Jaccard index of 0.199 (raw: 0.222). CLR logFC was essentially uncorrelated across cohorts—Pearson $r = 0.006$ over all common transcripts and $r = 0.026$ on the common significant subset ($n = 15{,}468$)—and directional concordance on that subset was 0.555, close to random. Gene-level overlap was higher (Jaccard 0.633; 11,067 shared genes; 78.6% of expressed multi-isoform genes in SRP229747 and 57.8% in SRP432629), consistent with the higher gene-level concordance observed in the Salmon-vs-RSEM comparison (Table 5). The near-zero logFC correlation is not an alignment artefact: on both cohorts the logFC column correlates with the moderated t statistic at $r = 0.91$ (SRP229747) and $r = 0.92$ (SRP432629), and large-effect transcripts (|logFC| > 0.5) number 58,900 and 28,494, respectively.

These values are descriptive only and are not interpreted as estimates of DTU prevalence, power, or effect magnitude. They do, however, sharpen the distinction between the two kinds of transferability examined here: the *diagnostic* (null uniformity, calibration increment) transfers to the independent cohort, whereas the *discovery set* does not. This is the expected consequence of the cohorts' different designs—paired tumour–adjacent-normal sampling with field cancerization in SRP432629 versus unpaired tumour–normal comparison in SRP229747—which change the tumour–normal effect structure rather than the null behaviour of the pipeline. Discovery-set transferability would require cohorts with matched designs, and is not claimed here.

### 5.3 Sample-size dependence of shared and cross-fitted strategies

Shared-sample null (default), five seeds per cell, mate-aware FDR (Table 7):

**Table 7.** Performance of shared-sample null estimation across sample sizes.

| n/group | Null uniformity median (max) | FDR raw → cal (median; cal max) | Power |
|---|---|---|---|
| 10 | 0.061 (0.079) | 0 → 0 | 0.005 |
| 15 | 0.066 (0.130) | 0.053 → 0 (0.077) | 0.050 |
| 25 | 0.053 (0.062) | 0 → 0 (0.077) | 0.165 |
| 50 | 0.058 (0.070) | 0.020 → 0.014 (0.046) | 0.545 |

Two operative conclusions. First, the shared-sample null is stable for $n \geq 25$ per group (calibrated FDR ≤ 0.046) and the calibration layer is recommended down to this boundary; below it, null Monte-Carlo variance grows (the $n = 15$ outlier of 0.130) and we advise reporting the diagnostic without FDR re-mapping. Second, cross-fitting ($K = 2$) is dominated by the shared-sample strategy at every feasible sample size: it is infeasible below $n = 16$/group (holdout < 4 per group), its holdout split-half nulls inflate at $n = 25$, and it sacrifices 25% of observed samples, halving power at $n = 50$ (0.270 vs 0.545). Cross-fitting is therefore retained only as a sensitivity analysis for studies that require strict exclusion of sample-reuse dependence. The full cross-fitted table is reported in Supplementary Table S4 (crossfit rows).

### 5.4 Comparison with established DTU methods

The compositional core was benchmarked against abundance-based and usage-based alternatives on real and simulated data (Supplementary Tables S1–S2): against transcript-abundance methods the CLR route separates usage changes from total-expression changes by construction; against the count-based divided-counts diffSplice route the two pipelines are complementary—diffSplice requires raw counts and a count-scale design matrix, whereas TranscriptRatio operates on TPM-style inputs directly and attaches the calibration layer described above. On the SRP229747 divided-counts diffSplice route, the split-half null was calibrated (frac(p<0.05) = 0.0424; Supplementary Table S16), confirming that the calibration layer is portable across the count-based and compositional routes.

The benchmark uses the per-gene construction (Section 2.7), which differs from the Section 5.1 global-proportion construction in biological variance and in whether counts are redrawn after the shift; the higher operating power here (~0.985 vs ~0.53 in Section 5.1) reflects the lower biological variance of this design, and the two sections are complementary characterisations rather than replicates.

A controlled head-to-head benchmark compared TranscriptRatio (raw and calibrated arms) against limma diffSplice (divided-counts route), DEXSeq and DRIMSeq on identical simulations with known ground truth ($G = 2{,}000$ genes, 2–6 isoforms each, 50 samples in balanced 25-vs-25 groups; 10% of genes carry a single-isoform usage shift with $|\log_2 \text{FC}| \in \{0.6, 1.0, 1.5\}$; per-gene multinomial splitting with gene-level totals and per-sample proportional noise; seeds 1–5; the simulation and ground-truth definitions are specified in Section 2.7). Ground-truth classes were **primary** (the shifted isoform), **mate** (other isoforms of a shifted gene—genuinely changed by within-gene renormalization and treated as true compositional changes, not nulls) and **other** (transcripts of unshifted genes—the true nulls). Median metrics across the five seeds are given in Table 8.

**Table 8.** Head-to-head benchmark on per-gene multinomial simulations (seeds 1–5; median across seeds). Power = fraction of shifted isoforms detected at BH q < 0.05; naive FDR counts mate plus other-gene false positives among all discoveries; mate-aware FDR counts other-gene false positives only.

| Method | Power | Naive FDR | Mate-aware FDR | Median significant | Tested |
|---|---|---|---|---|---|
| TranscriptRatio (raw) | 0.985 | 0.552 | 0.054 | 440 | 8,016 |
| TranscriptRatio (calibrated) | 0.985 | 0.550 | 0.043 | 438 | 8,016 |
| limma diffSplice (divided counts) | 0.995 | 0.609 | 0.100 | 510 | 8,016 |
| DEXSeq | 0.985 | 0.624 | 0.068 | 523 | 8,016 |
| DRIMSeq | 0.975 | 0.637 | 0.121 | 537 | 7,973 |

*Table note.* Naive FDR counts all non-primary discoveries (mate + other) as false positives. Because mate transcripts are genuine compositional changes under this ground truth, naive FDR is inflated for every method and is reported only to illustrate the distortion; mate-aware FDR counts other-gene discoveries only and is the discriminating metric. DRIMSeq tested 7,973 transcripts (rather than 8,016) due to its internal filtering. diffSplice overdispersion was a row-variance proxy on log-CPM; the real quasi-Poisson dispersion re-run gives mate-aware FDR 0.097 and median significant 504 (Section 5.4 text).

All five methods attained comparable primary power (0.975–0.995), but they differed sharply in false positives among true-null (other-gene) transcripts: the mate-aware FDR of the significant set was 0.043 for the calibrated TranscriptRatio arm, 0.054 for the raw arm, 0.068 for DEXSeq, 0.100 for diffSplice and 0.121 for DRIMSeq. The split-half empirical-null diagnostic of the CLR + moderated-t pipeline was uniform under the null (median frac(p<0.05) = 0.051, range 0.050–0.053), and calibration reduced the mate-aware FDR without a material loss of power (median significant count 440 raw vs 438 calibrated).

Two caveats apply, and both were addressed in follow-up checks. First, the overdispersion input to divided-counts diffSplice was initially a row-variance proxy on log-CPM because the simulation contains no inferential replicates. Re-running diffSplice with a real quasi-Poisson dispersion estimate ($\text{od} = \text{var}/\text{mean} - 1$, floor 0) changed the mate-aware FDR only marginally (0.100 → 0.097, −3%), left power unchanged (0.995), and reduced the median significant count from 510 to 504. The proxy therefore introduced only a small bias under this simulation, and the `catchSalmon` route remains the recommended real-data configuration where quantification-derived overdispersion is available. Second, per-method null uniformity was assessed in a dedicated pure-null simulation ($\text{shift\_frac} = 0$; Table 9). Under the null, the split-half diagnostic of TranscriptRatio was closest to the nominal 5% level (0.0513, +2.6%), followed by DEXSeq (0.0537, +7.4%), DRIMSeq (0.0612, +22%) and diffSplice (0.0732, +46%). These values are from a single pure-null configuration and are not a universal ranking, but they show that the null-uniformity diagnostic is not specific to TranscriptRatio and that the four methods differ in their nominal-null behavior under the same simulation.

**Table 9.** Null uniformity in a pure-null simulation ($\text{shift\_frac} = 0$). Values are the fraction of null p-values below 0.05; the "vs nominal" column is the relative deviation from the nominal 5% level.

| Method | frac(p < 0.05) | vs nominal 5% |
|---|---|---|
| TranscriptRatio (split-half) | 0.0513 | +2.6% |
| DEXSeq | 0.0537 | +7.4% |
| DRIMSeq | 0.0612 | +22% |
| diffSplice | 0.0732 | +46% |

*Table note.* Single pure-null configuration ($\text{shift\_frac} = 0$, same generator as Table 8); not a universal ranking. diffSplice values use the row-variance overdispersion proxy; the real quasi-Poisson dispersion re-run is reported in the text (mate-aware FDR 0.100 → 0.097, power unchanged).

### 5.5 TCGA applications

Pan-cancer application on UCSC Xena TcgaTargetGtex RSEM expected counts (GENCODE v23; 9,908 tumour vs normal samples; pre-specified candidate panel): transcript-ratio differences were observed across cohorts—e.g. SPI1 in 75%, KAZN in 71%, CD44 in 53% of tumour-vs-normal comparisons—with ratio testing detecting a higher fraction of significant transcripts than total-expression testing for the panel genes (e.g. KAZN: ratio 0.71 vs total 0.57). Ratio-correlation clustering exposed coherent isoform modules within KAZN. Cohort-stratified KAZN results and the full pan-cancer panel are reported in Supplementary Tables S17 and S2b.

### 5.6 Exploratory survival analysis

KAZN transcript ratios were tested as prognostic features beyond gene-level expression under pre-specified feature rules (nested Cox models; six cohorts—KIRC, LUAD, KIRP, LUSC, STAD, BRCA; 9,164 tumour samples). Cohort-specific associations were observed under the pc1 feature (KIRC $P = 0.010$, LUSC $P = 0.012$, KIRP $P = 0.034$), but leave-one-cohort-out validation was uniformly negative: the signals did not transfer across cohorts. We therefore report this as exploratory and explicitly do not claim generalisable prognostic utility; the LOCO discipline is itself part of the methodological contribution, having converted a positive-looking subgroup finding into an honest negative. Full survival results are reported in Supplementary Tables S18–S20.

## 6. Discussion

TranscriptRatio provides an integrated workflow for compositional differential transcript usage (DTU) analysis, combining within-gene transcript proportion modelling, CLR transformation, empirical Bayes moderated testing, and design-aware empirical-null assessment. The central motivation is that transcript abundance and transcript usage represent distinct biological and statistical quantities. Analyzing transcript-level abundance without accounting for the compositional constraint within each gene can conflate changes in absolute expression with redistribution of relative transcript contributions. TranscriptRatio addresses this distinction by defining within-gene transcript proportions as the primary quantities of interest and analyzing their log-ratio representation. Rather than introducing a new test statistic, the workflow integrates established compositional and empirical Bayes methods with procedures for assessing their behavior under the sample design of a particular study.

### Compositional modelling provides a distinct perspective on transcript regulation

A gene's transcript proportions are constrained to sum to one. Consequently, a change in the relative contribution of one transcript necessarily affects the proportions of its partners, even when their absolute abundances remain unchanged. This dependence is intrinsic to the definition of transcript usage and should not automatically be interpreted as independent regulation of every transcript whose proportion changes. Our simulations illustrate this distinction: when the abundance of one transcript is perturbed, re-normalization within the gene can also alter the proportions of other transcripts. These compositional partners may therefore be detected as differentially used even though they were not directly perturbed in the simulation.

This observation has an important implication for evaluating DTU methods. Ground truth should be defined at the level of the simulated biological perturbation and the corresponding gene-level compositional alternative, rather than by treating every transcript that was not directly injected with a change as a true null. A transcript can be indirectly affected through the compositional constraint and still represent a genuine change in transcript usage. Our mate-aware evaluation accounts for this distinction and avoids classifying expected compositional consequences as false discoveries. It also highlights why transcript-level abundance tests and compositional DTU tests should not be expected to identify identical sets of transcripts: they address different estimands.

The CLR transformation provides a standard representation of within-gene compositions for downstream statistical testing. Combined with empirical Bayes moderated t-statistics, it offers a practical way to analyze transcript proportions using familiar genomic modelling machinery. However, the resulting CLR coordinates are not independent: within each gene, they are constrained by the zero-sum relationship of the centered log-ratios. This dependence is an inherent feature of the representation and should be considered when interpreting transcript-level results and when designing extensions to the testing framework. TranscriptRatio should therefore be understood as a workflow for analyzing compositional transcript usage, rather than as a claim that CLR-transformed transcript measurements become independent observations.

### Empirical-null assessment complements moderated testing

An important finding of this study is that empirical-null assessment is useful even when the underlying moderated test is already reasonably calibrated. In the pilot analysis, within-condition split-half comparisons produced a null p-value distribution consistent with nominal behavior, with a median p-value of 0.5031 and 4.62% of tests below 0.05. Applying empirical calibration to the observed tumor-versus-normal contrast changed the number of global BH discoveries only modestly, from 9,124 to 9,427. Thus, in this setting, empirical-null assessment did not reveal a major calibration defect requiring correction. Instead, it provided evidence that the original moderated-testing procedure was behaving reasonably under the examined data and analysis configuration.

This distinction is important for the interpretation of empirical-null procedures. Calibration should not be treated as an obligatory correction applied to every dataset, nor should a change in the number of discoveries after calibration be interpreted as evidence of improved biological accuracy. The purpose of empirical-null assessment is first to examine whether the observed null behavior is compatible with the assumptions underlying the nominal testing procedure. Calibration may then be considered when the empirical evidence indicates a departure that warrants adjustment. When the original test is already well calibrated, the appropriate outcome may be to retain the original p-values and report the diagnostic evidence.

The known-truth simulations provide a complementary evaluation. Across the initial simulation seeds, raw and calibrated analyses showed similar median mate-aware false discovery proportions, while calibrated testing retained comparable or slightly higher power in the clean simulation arm. These results support the use of empirical-null assessment as a safeguard rather than establishing that calibration universally improves false discovery rate control. In the variance-misspecification simulations, empirical Bayes moderation appeared to absorb part of the introduced variance heterogeneity, and the expected null-tail inflation was not consistently observed. This suggests that the moderation step can itself provide some protection against certain forms of variance variation. However, this behavior was observed under the tested simulation settings and should not be generalized to all forms of heterogeneity or all transcriptomic datasets.

### Empirical-null estimation depends on sample design

The comparison between shared-sample split-half estimation and cross-fitted estimation demonstrates that empirical-null construction involves a trade-off between sample reuse and the effective sample size available for estimating the null distribution. Cross-fitting can reduce the dependence arising from using the same samples in null estimation and target testing. However, partitioning the data further reduces the number of samples available within each holdout subset. When these subsets become too small, the resulting pseudo-contrasts may provide an unstable estimate of the null distribution.

In our sample-size simulations, the shared-sample strategy showed relatively stable behavior from 25 samples per group under the tested design, whereas cross-fitted estimation was infeasible at smaller sample sizes and exhibited increased null-tail variability when the holdout subsets contained very few samples. At 50 samples per group, cross-fitting could be performed, but the reduction in the number of samples available for the observed contrast was accompanied by lower power than the shared-sample strategy. These results indicate that eliminating sample reuse is not necessarily advantageous when doing so substantially compromises the precision of empirical-null estimation or the effective sample size of the target analysis.

Accordingly, we use shared-sample split-half estimation as the default strategy in TranscriptRatio and treat cross-fitting as a sensitivity analysis when the cohort contains sufficient samples and concerns about sample reuse justify the additional partitioning. The sample-size observations from the present simulations provide practical guidance for the tested design, rather than a universal threshold applicable to all studies. The stability of empirical-null estimation will also depend on the number of transcripts tested, the fraction of true null hypotheses, the dependence structure among transcripts, and the heterogeneity of the underlying samples. Further simulations and independent datasets will be needed to characterize these factors more comprehensively.

A related consideration is that repeated split-half pseudo-contrasts are not independent observations. They may reuse samples and involve correlated transcripts, so the pooled collection of pseudo-contrast p-values should not be interpreted as an independent sample of arbitrary size. The empirical cumulative distribution function derived from these contrasts is an estimate whose precision depends on the number and diversity of the underlying partitions, as well as the dependence induced by sample reuse. Consequently, empirical-null assessment should report the split design, number of partitions, sample allocation, and relevant diagnostics. Marginal agreement between an empirical null distribution and a uniform distribution is informative, but does not by itself establish formal false discovery rate control under arbitrary dependence.

### Comparison with established DTU methods

The corrected comparison with the limma diffSplice workflow provides an important reference point for interpreting TranscriptRatio. After correcting the group contrast used in the original comparison, the two approaches showed broadly comparable behavior under the evaluated simulation settings. Under the strict-null condition, both maintained false discovery rates close to the nominal level. Under the simulated ratio-shift condition, both detected the intended compositional changes with high power. These results do not support a claim that TranscriptRatio is statistically superior to diffSplice.

Instead, the two approaches provide complementary routes to transcript-level analysis. TranscriptRatio is designed around transcript TPM input and within-gene proportions, making the compositional target explicit and allowing analysis without requiring integer transcript counts. Its additional components include empirical-null diagnostics, ratio-correlation clustering, and streaming extraction of gene blocks from large transcript matrices. These workflow characteristics may be useful in settings where transcript-level TPM matrices are available but the original count data or count-model metadata are not readily accessible. Nevertheless, TPM-based analysis has its own limitations and should not be interpreted as a universal replacement for count-based DTU methods. The choice of approach should depend on the available quantification data, the scientific estimand, and the assumptions of the statistical model.

### Practical considerations and limitations

Several practical and statistical limitations should be considered when interpreting TranscriptRatio results.

First, the CLR transformation requires a strategy for handling zero or very small transcript abundances. The pseudocount therefore affects the resulting log-ratio values, particularly for transcripts near the detection limit. Our sensitivity analyses showed that the numerical magnitude of estimated effects can change substantially across pseudocount settings, even when the overall analysis remains feasible. This indicates that pseudocount selection is not merely an implementation detail. The default value should be reported, and sensitivity to alternative values should be evaluated when low-abundance transcripts contribute materially to the findings. Although the CLR floor sensitivity analysis was comparatively stable over the examined range, this does not eliminate the dependence of log-ratio effect sizes on the pseudocount.

Second, empirical Bayes variance moderation was not successful in every gene block under the default trend setting. Some blocks generated warnings indicating that prior-variance estimation failed and that limma reverted to its default value. Although the overall pilot results remained consistent with the expected null behavior, these warnings require explicit treatment in the final implementation. The effects of alternative prior-variance settings, including disabling the trend option or excluding degenerate blocks where justified, should be evaluated and documented. Silent reliance on fallback behavior would make the analysis less reproducible.

Third, real tumor and normal samples are biologically and technically heterogeneous. Empirical-null comparisons within tumor samples provide a useful diagnostic for within-condition variability, but they cannot reproduce every source of variation present in a tumor-versus-normal contrast. In particular, tumor heterogeneity, molecular subtypes, batch effects, tissue composition, and differences in sample processing may influence the observed test-statistic distribution. A split-half null derived from one biological condition should therefore be interpreted as a design-specific reference, not as a complete model of all confounding factors in the target contrast.

Fourth, the real-data applications in the current study do not provide an independent ground truth for transcript-usage changes. The observed tumor-normal differences demonstrate the applicability of the workflow but cannot, by themselves, establish the biological accuracy of every detected transcript. Similarly, the analysis of a limited number of multi-transcript genes cannot establish the prevalence of a particular pattern across all genes or cancer types. Independent bulk RNA-seq replication will be important for evaluating the reproducibility of the identified signals and the transferability of empirical-null diagnostics to datasets generated by different studies and experimental protocols.

Finally, the downstream survival module should be interpreted separately from the primary DTU analysis. Cohort-specific associations between transcript-ratio features and survival were observed in some analyses, but the leave-one-cohort-out evaluation did not demonstrate consistent incremental prognostic value across the examined cohorts. These findings do not support a general claim that transcript-ratio features improve survival prediction across cancer types. Rather, the survival module provides an exploratory downstream application whose predictive utility requires further independent validation and careful control of feature selection.

## 7. Conclusions

TranscriptRatio integrates compositional transcript-usage analysis with empirical-null assessment in a workflow designed for transcript TPM matrices and large-scale transcriptomic data. The main contribution is an integrated, reproducible workflow that makes compositional structure and design-dependent calibration explicit. The simulation results support the workflow under the conditions examined, while the shared-sample versus cross-fitted comparison highlights the limitations imposed by finite sample sizes and sample reuse. By reporting both positive and negative findings, including the comparable performance with diffSplice, the sensitivity to pseudocount choice, and the absence of consistent cross-cohort prognostic improvement, this study defines both the practical utility and the current boundaries of TranscriptRatio. Independent bulk RNA-seq replication will be an important next step in assessing the reproducibility and broader applicability of the workflow.

## Availability

The package is available at <https://github.com/zhumaxim/TranscriptRatio> (current version tag v1.0.0, latest validated commit a68ed63). Zenodo DOI [TODO: assign upon acceptance]. The simulation and validation scripts, random seeds, software versions and output locations are recorded in the Supplementary Material (Supplementary Methods SM4) and in the Zenodo archive.

## References

1. Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK. limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research*. 2015;43(7):e47.
2. Anders S, Reyes A, Huber W. Detecting differential usage of exons from RNA-seq data. *Genome Research*. 2012;22(10):2008–2017. (DEXSeq)
3. Nowicka M, Robinson MD. DRIMSeq: a Dirichlet-multinomial framework for multivariate count outcomes in genomics. *F1000Research*. 2016;5:1356. (DRIMSeq)
4. Smyth GK. Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. *Statistical Applications in Genetics and Molecular Biology*. 2004;3(1):Article3. (limma empirical Bayes)
5. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*. 2014;15(12):550. (DESeq2, cited in Introduction)
6. Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics*. 2010;26(1):139–140. (edgeR, cited in Introduction)
7. Zhu A, Srivastava A, Ibrahim JG, Patro R, Love MI. Nonparametric expression analysis using inferential replicate counts. *Nucleic Acids Research*. 2019;47(18):e105. (swish)
8. Gilis J, Vitting-Seerup K, Van den Berge K, Clement L. satuRn: Scalable analysis of differential transcript usage for bulk and single-cell RNA-sequencing applications. *F1000Research*. 2021;10:374.
9. Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C. Salmon provides fast and bias-aware quantification of transcript expression. *Nature Methods*. 2017;14(4):417–419. (Salmon)
10. Li B, Dewey CN. RSEM: accurate transcript quantification from RNA-Seq data with or without a reference genome. *BMC Bioinformatics*. 2011;12:323. (RSEM)
11. Frankish A, Diekhans M, Jungreis I, et al. GENCODE 2021. *Nucleic Acids Research*. 2021;49(D1):D916–D923. (GENCODE v36/v23)
12. Goldman MJ, Craft B, Hastie M, et al. Visualizing and interpreting cancer genomics data via the Xena platform. *Nature Biotechnology*. 2020;38(6):675–678. (UCSC Xena TCGA/GTEx)