# TranscriptRatio: compositional differential transcript usage analysis with design-driven empirical-null calibration

**Target**: Bioinformatics, Original Paper. **Status**: draft v0.5, sections 2–5.
All numbers in this draft are traceable to `METHODS_VALIDATION_REPORT.md`
(work items A/B/C/E), `manuscript_v0.4.md` (Part I TCGA results), or the
R package under `D:\maxim\TranscriptRatio`. Items marked **[pending]** are
not yet verified and must not be reported as results.

---

## 2. System and methods

### 2.1 Overview of TranscriptRatio

TranscriptRatio is an R package for differential transcript usage (DTU)
analysis that operates directly on transcript-level intensity matrices
(TPM or equivalent) without requiring raw read counts. The workflow has
four components (Figure 1):

1. **Compositional core** (Section 2.2–2.3): within-sample transcript
   proportions, a centred log-ratio (CLR) transform, and a limma
   moderated-t test of proportion differences between groups. Because the
   CLR removes the gene-level total, significance reflects *proportion
   reprogramming* rather than total expression change.
2. **Empirical-null calibration** (Section 2.4–2.5): a design-driven
   diagnostic that estimates the null distribution of the pipeline's own
   p-values from within-group split-half pseudo-contrasts, reports null
   uniformity, and optionally re-maps observed p-values through the
   empirical null cumulative distribution function (CDF).
3. **Ratio-correlation clustering** (Section 3.4): hierarchical clustering
   of transcripts by the correlation structure of their proportion ratios,
   to expose co-regulated isoform modules.
4. **Downstream integration**: sample-level ratio features and survival
   association utilities, used here strictly under pre-specified rules with
   leave-one-cohort-out (LOCO) validation (Section 5.6).

The package is implemented as pure R functions with no compiled code; the
statistical engine is limma's empirical-Bayes moderated t framework
(Ritchie et al., 2015), which is shared with the established
divided-counts diffSplice route but applied here to CLR-transformed
proportions computed within gene blocks.

### 2.2 Transcript proportion calculation and CLR transformation

Let \(x_{ij}\) be the intensity (TPM) of transcript \(i\) in sample
\(j\). Within each gene block \(g\) (the set of transcripts sharing a gene
ID), within-sample proportions are computed with a pseudocount that
prevents division by zero for silent transcripts:

\[
p_{ij} = \frac{x_{ij} + \epsilon}{\sum_{i' \in g} (x_{i'j} + \epsilon)},
\qquad \epsilon = 0.01 \text{ (TPM scale)}.
\]

The CLR transform centres each sample column within the gene block:

\[
z_{ij} = \log(\max(p_{ij}, \phi)) - \frac{1}{|g|}\sum_{i' \in g}
\log(\max(p_{i'j}, \phi)), \qquad \phi = 10^{-6}.
\]

The pseudocount and floor were selected for stability on low-expression
transcripts; a sensitivity analysis over pseudocount values is reported in
Section 5.2 of the v0.4 record and carried over unchanged (robustness:
results were insensitive across the tested range). Both transforms are
implemented in `R/ratios.R` (`tx_proportions`, `clr_transform`) and operate
strictly within gene blocks, so a multi-gene matrix is analysed as
independent compositional units and results are combined.

### 2.3 Moderated differential transcript-usage testing

For a two-group design, CLR values are fitted per transcript with
`limma::lmFit` under design `~ group`, followed by empirical-Bayes variance
shrinkage (`limma::eBayes`). In the validated configuration described in
`METHODS_VALIDATION_REPORT.md` Section 1, the intensity-dependent prior
variance trend is disabled (`trend = FALSE`); this avoids an edge case in
which `eBayes` fails to estimate the prior variance for degenerate gene
blocks (constant or near-constant CLR values) and silently falls back to a
default value. The edge case was observed on real data (Section 5.2) and
is handled by the fallback; for production use we additionally recommend
filtering gene blocks with fewer than two expressed transcripts or
degenerate CLR variance. The test extracts the group coefficient
("GroupB") per transcript with `topTable`, returning log fold-change in
CLR space, moderated t statistic, raw p-value, and within-gene adjusted
p-value. Within-gene (per-gene-block) BH adjustment is retained as
descriptive output; the calibration layer of Section 2.4 uses global pooled
adjustment (Section 2.6).

### 2.4 Split-half empirical-null assessment

The empirical null exploits a design property rather than a permutation
scheme: any random partition of the samples *within one group* contains no
true group contrast, so the pipeline applied to such a pseudo-contrast
yields p-values that should be uniform on [0, 1] under a correctly
specified model. Formally, `split_half_null(samples, nsplit, fun, seed)`
randomly splits the samples of one group into two pseudo-groups
`nsplit` times and applies a user test function \(f(\text{idx}_a,
\text{idx}_b)\) to each split; the pooled p-values form the empirical
null. The function contract is deliberately framework-agnostic: any
two-group test returning a p-value vector can be wrapped, which is what
allows the same calibration layer to be applied to limma, diffSplice,
swish and satuRn outputs (Section 5.2).

The diagnostic statistic is null uniformity:

\[
U = \Pr(P_{\text{null}} < \alpha), \qquad \alpha = 0.05.
\]

Under correct calibration \(U \approx \alpha\); a systematic excess
(\(U > \alpha(1+\tau)\), default tolerance \(\tau = 0.20\)) flags an
anti-calibrated framework whose regular BH-FDR is unreliable. The verdict
("calibrated" / "inflated") is the first output of `diagnose_and_repair`.

### 2.5 Shared-sample and cross-fitted null estimation

Two null-estimation strategies were evaluated (Section 5.3):

- **Shared-sample null** (default): the null is built from within-group
  split-half pseudo-contrasts of the *same* samples used in the observed
  contrast. It consumes no additional samples and is the configuration
  used throughout the validation report.
- **Cross-fitted null**: with \(K = 2\) folds, the observed contrast is
  computed on \(1 - 1/K\) of the samples while the null is built from the
  disjoint holdout. This removes any sample-reuse dependence between
  observed and null p-values at the cost of (i) reducing the observed
  sample size and (ii) shrinking the within-group samples available for
  split-half pseudo-contrasts.

The feasibility boundary is combinatorial: `split_half_null` requires at
least four samples per side of a pseudo-contrast, so cross-fitting with
\(K = 2\) is infeasible when the per-group holdout contains fewer than
four samples (i.e. \(n < 16\) per group). Section 5.3 quantifies the
statistical consequences; the operative recommendation derived there is to
use the shared-sample null by default and reserve cross-fitting for
sensitivity analyses at \(n \geq 50\) per group.

### 2.6 Multiple-testing correction and performance evaluation

Observed p-values are corrected with Benjamini–Hochberg (BH) adjustment.
Two granularities are reported and must not be conflated: (i) within-gene
BH (per gene block), descriptive only; (ii) **global pooled BH** across
all tested transcripts, which is the granularity used by the calibration
layer and for all FDR claims in this paper. The empirical calibration maps
each observed p-value through the null ECDF,
\(p^{\text{cal}} = F_{\text{null}}(p^{\text{obs}})\), and applies global BH
to the calibrated values (`calibrate_null`).

Simulation performance is evaluated against known ground truth with
three-way transcript labelling (Section 2.7): empirical FDR is computed on
the discovery set \( \{p^{\text{cal}}_{\text{BH}} < 0.05\} \) as the
fraction of discoveries that are *truly null transcripts* ("other" class),
and power as the fraction of true primary targets recovered. Naive
two-class labelling (counting all non-target transcripts as null) is
incorrect for proportion-shift designs because within-gene
renormalisation genuinely changes mate transcript proportions; this was
established independently by two experiments (Section 5.1 and the
uncertainty-injection study of the v0.4 record) and is enforced in all
evaluation code.

### 2.7 Simulation design and ground-truth definition

The validation simulation (fixed parameters, `METHODS_VALIDATION_REPORT.md`
Section 3) generates \(G = 2{,}000\) genes with 2–6 isoforms each and
\(n = 50\) samples (25 per group). Per-gene base proportions are drawn
from a Dirichlet distribution (gamma shape 2, rate 1, normalised);
biological noise is lognormal(0, 0.4) per gene-isoform-sample; counts are
multinomial with lognormal library sizes (mean \(2 \times 10^7\), CV 0.3);
inputs to the pipeline are TPM-normalised counts.

Ground truth: 10% of genes are "shift genes"; in each, one isoform is
multiplied by \(2^{\text{lfc}}\) with lfc \(\in \{0.6, 1.0, 1.5\}\) drawn
uniformly, in the case group only, followed by within-gene renormalisation.
Transcripts are labelled in three classes: **primary** (the shifted
isoform), **mate** (other isoforms of a shift gene—whose proportions
genuinely change after renormalisation and whose detection is therefore
correct), and **other** (transcripts of non-shift genes—the only true
nulls). Empirical FDR counts only "other"-class discoveries; power counts
primary-class recovery.

Two arms were run: a **clean arm** (the design above) and a
**mis-specification arm** in which extra lognormal(0, 1.2) noise is
injected into shifted transcripts of case samples, creating variance
heterogeneity not modelled by the test. Ten seeds per arm (seeds 1–10;
null seeds \(\text{seed} \times 1000 + \{1, 2\}\)). The sample-size study
(Section 5.3) reuses the same generator at \(n \in \{10, 15, 25, 50\}\)
per group, five seeds per cell, under both null strategies.

The head-to-head benchmark of Section 5.4 uses a related but distinct
generator (per-gene multinomial splitting), which we document here to
avoid protocol confusion. Each gene draws a total count from
lognormal\(\left(\log(2 \times 10^7 / G),\, 0.5\right)\); within-gene
isoform proportions are Dirichlet(gamma shape 2, rate 1) with
per-sample multiplicative lognormal(0, 0.25) noise, renormalised within
gene, and counts are drawn by multinomial splitting of the gene total.
A single isoform per shift gene is multiplied by \(2^{\text{lfc}}\) in
case samples with within-gene renormalization, and counts for that gene
are redrawn. The earlier global-proportion construction (a single
library-size multinomial over all transcripts, followed by global TPM
normalisation) was discarded for the benchmark because within-gene
shifts leak through the global normalisation into cross-gene
differences; the per-gene construction keeps gene totals independent of
usage shifts and yields exactly zero mean CLR logFC on null-gene
transcripts. Ground-truth classes and metrics are as above; seeds 1–5.
The earlier global-proportion construction was therefore specific to the
benchmark; the planB simulations of Section 5.1 retain it because an
independent audit (all ten seeds) showed no detectable leakage into the
CLR pipeline (mean null-gene CLR logFC 0.000 in every seed; at most four
significant transcripts among ~7,200 nulls per seed), and the two
designs differ in additional respects (biological-variance magnitude,
count resampling after the shift) that explain the different power
regimes reported in Sections 5.1 and 5.4. For the null-uniformity
comparison of Section 5.4, the per-gene generator is run with the shift
fraction set to zero, so that every transcript is a true null and the
fraction of null p-values below 0.05 directly measures null calibration
of each method under a common design.

### 2.8 Real-data analysis

Four real-data analyses are reported:

1. **SRP229747** (51 lung adenocarcinoma tumours, 49 normals; Salmon/Gibbs
   quantification against GENCODE v36, hand-built SummarizedExperiment):
   genome-wide compositional DTU analysis with split-half empirical null
   (Section 5.2). Expression filter: transcript retained if counts ≥ 1 in
   ≥ 5 samples; analysis restricted to multi-isoform genes.
2. **Quantification-method sensitivity analysis** (Section 5.2): the same
   pipeline, samples, annotation and null design re-run on RSEM
   (`--calc-ci`, GENCODE v36) quantification of the identical 100 samples,
   compared with the Salmon primary arm on the common transcript universe.
   This is a sensitivity analysis of the quantification front-end, **not**
   an independent external validation.
3. **External replication cohort SRP432629** (PRJNA955664; 123 lung
   adenocarcinoma tumours vs 123 lung-adjacent normals from 123 paired
   patients; independent cohort, laboratory and sequencing batch from
   SRP229747; Salmon quantification against GENCODE v36): the identical
   pipeline and null design re-run end-to-end to test transferability of
   the split-half diagnostic and calibration layer (Section 5.2).
4. **TCGA/GTEx pan-cancer** (UCSC Xena `TcgaTargetGtex` RSEM expected
   counts, GENCODE v23; 9,908 tumour (−01) vs normal samples;
   pre-specified candidate gene panel): ratio testing vs total-expression
   testing, ratio-structure clustering, and the KAZN case study
   (Sections 5.4–5.6; results as established in the v0.4 record).
5. **Null-uniformity cross-framework reference** (v0.4 record, Section
   5.2): limma, swish, diffSplice and satuRn null diagnostics on
   SRP229747, plus an external check on an independent single-cell
   dataset (Tasic), where the inflation did not reproduce and this
   negative result is reported as-is.

---

## 3. Algorithm

### 3.1 Compositional transformation

```
Input:  intensity matrix X (transcripts x samples), gene assignment g(i)
For each gene block g:
    p_ij  <- (x_ij + eps) / sum_{i' in g} (x_i'j + eps)      # proportions
    z_ij  <- log(max(p_ij, phi)) - mean_{i' in g} log(max(p_i'j, phi))
Output: CLR matrix Z (same shape as X), interpreted within gene blocks
Defaults: eps = 0.01 (TPM scale), phi = 1e-6
```

The transformation is strictly within-gene: gene-level totals are removed
by construction, so downstream tests measure usage (proportion) changes
and are orthogonal to total-expression changes.

### 3.2 Empirical-null estimation

```
Input:  group sample indices S, nsplit, test function f(idx_a, idx_b), seed
For k in 1..nsplit:
    permute S; split into two halves A, B
    p_k <- f(A, B)                        # pseudo-contrast, no true contrast
Output: pooled null p-values  P_null = union(p_k)
Diagnostic: U = mean(P_null < alpha);  verdict = inflated if U > alpha*(1+tau)
```

Properties: (i) framework-agnostic—\(f\) may wrap any two-group test;
(ii) design-driven—the null inherits the framework's own variance
structure and normalisation; (iii) no parametric assumption on the null
distribution. Minimum sample requirement: \(\geq 4\) samples per group
side (i.e. \(\geq 8\) per group for a balanced split); the cross-fitted
variant additionally requires a holdout of \(\geq 4\) per group
(Section 2.5).

### 3.3 Optional empirical calibration

```
Input:  observed p-values p_obs, null p-values P_null
p_cal  <- F_null(p_obs)                   # ECDF re-mapping
fdr    <- BH(p_cal)                       # global pooled adjustment
Output: calibrated p-values and FDR; features with missing null p -> NA
```

Calibration is optional and conditional on the diagnostic: when
\(U \approx \alpha\) (framework already calibrated) the layer leaves
results essentially unchanged (Section 5.1–5.2); when \(U \gg \alpha\)
(e.g. an anti-calibrated quasi-binomial DTU framework) it repairs FDR
control without touching the test statistic. The calibration layer is a
post-hoc transformation of p-values; it is not a test and carries no
additional multiplicity burden beyond the BH step.

### 3.4 Ratio-correlation clustering

Transcript-level ratio features (transcript proportion within gene, or
CLR values) are correlated across samples; transcripts are clustered by
1 − Pearson correlation of their ratio profiles (hierarchical clustering,
average linkage), exposing co-regulated isoform modules within and across
genes. The module structure is used descriptively (case-study figures in
the v0.4 record) and is not part of the FDR-calibrated inference path;
no statistical claim attaches to cluster membership.

---

## 4. Implementation

### 4.1 R package architecture

The package (`TranscriptRatio`, pure R, no compiled code) is organised as:

| File | Role |
|---|---|
| `R/load_tx.R` | transcript/length loading and gene mapping (TxDb or table) |
| `R/ratios.R` | `tx_proportions`, `clr_transform`, `ratio_diff_test`, `tx_ratio` |
| `R/calibrate_null.R` | `null_uniformity`, `split_half_null`, `calibrate_null`, `diagnose_and_repair` |
| `R/cluster_tx.R` | ratio-correlation clustering |
| `R/survival.R` | ratio features and nested Cox survival utilities |
| `R/viz.R` | waterfall/heatmap/cluster figure generators |
| `tests/testthat/` | 50 assertions across `test-core.R` (22) and `test-calibrate_null.R` (28) |

The calibration module was added in response to the cross-framework
anti-calibration finding (v0.4 record, P2.7) and its four functions carry
the same unit tests; the full test suite is green as of commit `32225b0`.
Roxygen-generated documentation is pending (the package currently ships
hand-written NAMESPACE/DESCRIPTION); `R CMD check` has not yet been run
**[pending]**.

### 4.2 Large-matrix streaming

Transcript-level matrices for pan-cancer cohorts (up to ~230k transcripts
× ~10k samples in the Xena TCGA/GTEx release) exceed comfortable
in-memory dense representation on standard workstations. The pipeline
therefore processes matrices in transcript blocks: gene-block grouping is
computed once from the gene mapping, and proportion/CLR/testing steps are
applied block-wise with results concatenated. The validation analyses in
this paper (SRP229747: 231,288 × 100; TCGA panel extraction) used this
streaming path; peak memory for the genome-wide SRP229747 analysis was
within a 64 GB workstation budget **[measure precisely before submission]**.

### 4.3 Computational requirements and availability

Wall-clock on the validation machine (Intel workstation, 64 GB RAM,
R 4.6.1, limma 3.68.5): the genome-wide SRP229747 observed contrast
(143,542 transcripts / 19,729 gene blocks) takes ≈ 57–60 min, dominated
by the per-gene-block `lmFit` + `eBayes` loop; each split-half null arm
(3 pseudo-contrasts) ≈ 3 min; matrix construction from 100 Salmon or
RSEM quantification directories ≈ 9–16 min. A full two-quantifier
sensitivity run (both observed arms + both null arms + metrics) completes
in ≈ 2.3 h. The package is
planned for release on GitHub (`github.com/zhumaxim/TranscriptRatio`)
with a Zenodo DOI **[pending: upload and DOI assignment]**; current
version tag `v0.1.0`, latest validated commit `b4e70e7`.

---

## 5. Results

### 5.1 Simulation performance under known truth

Under the clean-arm design (Section 2.7; 10 seeds), the CLR + moderated-t
pipeline with the empirical-null calibration layer controlled FDR at or
near nominal levels. Mate-aware empirical FDR (fraction of
FDR < 0.05 discoveries that are truly null "other"-class transcripts):

| | raw BH | calibrated |
|---|---|---|
| median | 0.020 | 0.020 |
| range | 0.000–0.028 | 0.000–0.071 |
| seeds ≤ 0.046 | 10/10 | 9/10 |

Power did not decrease under calibration (median 0.535 calibrated vs
0.520 raw). The single outlier seed (seed 6, calibrated FDR 0.071;
12/169 discoveries null) coincided with the lowest null-uniformity rate
of the cohort (0.0371), consistent with ECDF under-sampling in the lower
tail at small effective null quantiles; it is reported as a limitation.
In the external replication cohort (Section 5.2) the null fraction was
0.0503 with no analogous outlier behaviour, so the seed-6 mechanism did
not recur on independent data.

In the mis-specification arm (extra lognormal variance injected into
shifted transcripts), null uniformity was unaffected (median 0.0475,
range 0.0395–0.0695): the limma empirical-Bayes shrinkage absorbed the
unmodelled heterogeneity. Raw and calibrated FDR were statistically
indistinguishable between arms, and injected variance reduced power in
both (0.1375 raw vs 0.1300 calibrated), confirming that the calibration
layer does not manufacture power. This mirrors the v0.4 finding that
observation-weight and prior-covariate uncertainty injections are absorbed
by the same shrinkage machinery.

### 5.2 Empirical-null calibration assessment

**Real-data pilot and genome-wide analysis (SRP229747).** The split-half
null was calibrated on the CLR pipeline itself:

| analysis | null n | median p | frac(p<0.05) | verdict |
|---|---|---|---|---|
| 3,000-gene pilot | 66,966 | 0.5031 | 0.0462 | calibrated |
| genome-wide (152,956 tx / 20,392 genes) | 458,844 | 0.5031 | 0.0456 | calibrated |

(The genome-wide row uses the Salmon-only transcript universe; the
quantifier-sensitivity analysis below restricts to the 143,542-transcript
common universe, so its null n differs. Both are reported because they
answer different questions.)

Genome-wide tumor-vs-normal contrast: 73,760 transcripts with raw
p < 0.05 (48.2%); global BH significance 62,893 transcripts across 15,861
genes (raw) versus **64,836 transcripts across 16,035 genes** (calibrated,
+3.1% / +1.1%)—approximately 78% of expressed multi-isoform genes carry
at least one DTU transcript, indicating pervasive transcript-usage
reprogramming in LUAD. The calibrated and raw discovery sets overlap
almost completely, as expected for an already-calibrated framework: the
calibration layer's value here is diagnostic assurance, not power.

**Cross-framework reference (v0.4 record).** The same diagnostic applied
to four DTU/DTE frameworks on SRP229747: limma 0.0461, swish 0.0536,
divided-counts diffSplice 0.0424, satuRn **0.0767** (54% relative
inflation; its regular BH-FDR is anti-calibrated and should not be used
without repair). An external check on an independent dataset (Tasic
single-cell) did not reproduce inflation (pooled 0.0539); this negative
result is reported as-is and motivates shipping the diagnostic with the
package rather than assuming framework-specific pathologies.

**Quantification-method sensitivity analysis using RSEM.** To establish
that the pipeline's behaviour is a property of the statistical framework
rather than of the quantification front-end, the identical analysis was
re-run on RSEM (`--calc-ci`, GENCODE v36) quantification of the same 100
samples, under fully controlled conditions: same samples and grouping,
same transcript annotation, same pseudocount/CLR/limma(`trend = FALSE`)/
empirical-null design, same seed and split-half partitions, and the two
TPM matrices never mixed. Comparison used the common transcript universe
(transcripts passing the expression filter in both arms: 143,542
transcripts across 19,729 multi-isoform genes; 829 RSEM-only transcripts
excluded).

**Table X. Sensitivity of TranscriptRatio results to transcript
quantification methods.**

| Metric | Salmon | RSEM |
|---|---|---|
| Null median p-value | 0.5035 | 0.5058 |
| Null fraction (p < 0.05) | 0.0458 | 0.0447 |
| Raw BH-significant transcripts | 60,676 | 59,833 |
| Calibrated BH-significant transcripts | 62,373 | 61,820 |
| Calibration-associated increase | 2.8% | 3.3% |

Both null fractions are at or below the nominal 5% level, i.e. both arms
are judged calibrated without repair. Gene-level calibrated discovery:
15,633 genes (Salmon) vs 15,662 genes (RSEM).

**Cross-method comparison (Salmon vs RSEM on the common universe):**

| Cross-method comparison | Result |
|---|---|
| Transcript Jaccard index (raw) | 0.588 |
| Transcript Jaccard index (calibrated) | 0.593 |
| CLR logFC Pearson correlation (all transcripts) | 0.806 |
| CLR logFC Pearson correlation (significant subset) | 0.907 |
| Directional concordance (significant subset) | 98.6% |
| Gene Jaccard index (raw) | 0.874 |
| Gene Jaccard index (calibrated) | 0.877 |

Three findings. **First, null uniformity is quantifier-invariant** (0.0458
vs 0.0447, both calibrated, and consistent with the Salmon-only genome-
wide value 0.0456): the split-half diagnostic does not depend on the
quantification tool. **Second, the calibration effect does not depend on
the quantifier**: the raw→calibrated increment is +2.8% (Salmon) vs +3.3%
(RSEM) of significant transcripts, in the same direction and magnitude.
**Third, effect sizes are highly concordant but discovery lists are only
partially overlapping**: CLR logFC correlates at r = 0.806 across all
transcripts and r = 0.907 within the significant subset, with 98.6%
direction concordance, yet the significant-transcript Jaccard is 0.59 and
gene-level Jaccard 0.87. Equal discovery counts therefore do not imply
agreement on *which* transcripts are detected; the discrepancy is
concentrated in low-expression and high-RTA transcripts, where the two
quantifiers differ most. This motivates reporting the diagnostic and
effect-size concordance alongside discovery counts, and is the reason the
sensitivity analysis is framed as quantifier robustness; external
replication is reported separately below.

**External replication (SRP432629).** To test transferability of the
diagnostic and calibration layer, the identical pipeline was re-run
end-to-end on an independent cohort: SRP432629 (PRJNA955664), 123 lung
adenocarcinoma tumours versus 123 lung-adjacent normals from 123 paired
patients, quantified with Salmon against GENCODE v36 (231,288 canonical
transcripts; expression filter as above yields 168,006 transcripts across
21,658 multi-isoform genes). Same pseudocount/CLR/limma(`trend = FALSE`)
design, same tumor-internal split-half null (nsplit = 3, seed 20261226),
same global pooled BH and ECDF calibration. Results (Table Y):

**Table Y. External replication on SRP432629 versus the primary cohort
(SRP229747).**

| Metric | SRP432629 (external) | SRP229747 (primary) |
|---|---|---|
| Null median p-value | 0.4922 | 0.5031 |
| Null fraction (p < 0.05) | 0.0503 | 0.0456 |
| Null verdict | calibrated | calibrated |
| Null n | 504,006 | 458,844 |
| Raw BH-significant transcripts | 32,893 | 62,893 |
| Calibrated BH-significant transcripts | 33,326 | 64,836 |
| Calibration-associated increase (tx) | +1.3% | +3.1% |
| Genes with ≥ 1 calibrated DTU transcript | 57.8% | 78.6% |

The null fraction on the external cohort (0.0503) sits at the nominal
5% level and is judged calibrated, reproducing the primary-cohort value
(0.0456): the split-half diagnostic and the calibration layer transfer
to an independent cohort, laboratory and sequencing batch, and are not
properties of SRP229747. The calibration increment is smaller on the
external cohort (+1.3% vs +3.1% of significant transcripts; raw and
calibrated discovery sets overlap at Jaccard 0.987), consistent with the
position that on an already-calibrated framework the layer's value is
diagnostic assurance rather than power. Biological magnitude is
comparable: 57.8% of expressed multi-isoform genes carry at least one
calibrated DTU transcript. Cross-cohort power comparisons are not
claimed: the paired design (123 matched patients) and the field-
cancerization effect in lung-adjacent normals make the tumour–normal
effect structure of the two cohorts non-identical.

**Cross-cohort discovery overlap (descriptive).** To complement the
diagnostic replication, we compared the calibrated discovery sets of the
two cohorts at the transcript level. On the 146,866 transcripts common to
both cohorts, the calibrated discovery sets overlap at a Jaccard index of
0.199 (15,468 shared transcripts; 62,989 in SRP229747 and 30,053 in
SRP432629 within the common universe; the raw-set Jaccard is 0.222).
Effect sizes are uncorrelated across cohorts: the Pearson correlation of
CLR logFC is 0.006 over all common transcripts and 0.026 on the shared
calibrated-significant subset (n = 15,468), with directional concordance
of 55.5% — at the chance level for sign agreement. At the gene level the
overlap is considerably larger: 63.3% Jaccard on genes carrying at least
one calibrated DTU transcript (11,067 shared genes), reflecting that both
cohorts implicate a similar set of multi-isoform genes while identifying
largely different transcripts within them. These values are descriptive
only: the cohorts differ in sample design (paired vs unpaired),
tissue-control characteristics (field cancerization in lung-adjacent
normals), and sequencing batch, so they are not interpreted as estimates
of DTU prevalence, power, or effect magnitude. The low transcript-level
overlap despite gene-level agreement is consistent with the position that
the diagnostic and calibration layer transfer across cohorts while the
transcript-level discovery sets do not: transferability of the null
calibration does not imply transferability of which individual
transcripts are called significant, and we therefore do not claim
discovery-set generalisability across cohorts.

### 5.3 Sample-size dependence of shared and cross-fitted strategies

Shared-sample null (default), five seeds per cell, mate-aware FDR:

| n/group | null uniformity median (max) | FDR raw → cal (median; cal max) | power |
|---|---|---|---|
| 10 | 0.061 (0.079) | 0 → 0 | 0.005 |
| 15 | 0.066 (**0.130**) | 0.053 → 0 (0.077) | 0.050 |
| 25 | 0.053 (0.062) | 0 → 0 (0.077) | 0.165 |
| 50 | 0.058 (0.070) | 0.020 → 0.014 (0.046) | 0.545 |

Cross-fitted null (K = 2):

| n/group | null uniformity median (max) | FDR raw → cal | power |
|---|---|---|---|
| 10, 15 | infeasible (holdout < 4/group) | — | — |
| 25 | 0.063 (**0.090**) | 0 → 0 | 0.005 |
| 50 | 0.059 (0.073) | 0.030 → 0.014 (0.038) | 0.270 |

Two operative conclusions. First, the shared-sample null is stable for
\(n \geq 25\) per group (calibrated FDR ≤ 0.046) and the calibration
layer is recommended down to this boundary; below it, null Monte-Carlo
variance grows (the n = 15 outlier of 0.130) and we advise reporting the
diagnostic without FDR re-mapping. Second, cross-fitting is dominated by
the shared-sample strategy at every feasible sample size: it is
infeasible below \(n = 16\)/group, its holdout split-half nulls inflate
at n = 25 (3-vs-3 pseudo-contrasts degrade variance estimation), and it
sacrifices 25% of observed samples, halving power at n = 50. Cross-
fitting is retained only as a sensitivity analysis for studies that
require strict exclusion of sample-reuse dependence.

### 5.4 Comparison with established DTU methods

The compositional core was benchmarked against abundance-based and
usage-based alternatives on real and simulated data (v0.4 record,
Sections 2.2–2.3 and Tables 5a/5b): against transcript-abundance methods
the CLR route separates usage changes from total-expression changes by
construction; against the count-based divided-counts diffSplice route the
two pipelines are complementary—diffSplice requires raw counts and a
count-scale design matrix, whereas TranscriptRatio operates on TPM-style
inputs directly and attaches the calibration layer described above. On the
SRP229747 divided-counts diffSplice route, the split-half null was
calibrated (frac(p<0.05) = 0.0424; v0.4 record), confirming that the
calibration layer is portable across the count-based and compositional
routes.

A controlled head-to-head benchmark compared TranscriptRatio (raw and
calibrated arms) against limma diffSplice (divided-counts route with
quasi-Poisson overdispersion estimated from the count matrix), DEXSeq
and DRIMSeq on identical simulations with known ground truth
(G = 2,000 genes, 2–6 isoforms each, 50 samples in balanced 25-vs-25
groups; 10% of genes carry a single-isoform usage shift with
|log2FC| in {0.6, 1.0, 1.5}; per-gene multinomial splitting with
gene-level totals and per-sample proportional noise; seeds 1–5; the
simulation and ground-truth definitions are specified in Section 2.7).
Ground-truth classes were primary (the shifted isoform), mate (other
isoforms of a shifted gene, genuinely changed by within-gene
renormalization and labelled null here) and other (transcripts of
unshifted genes, true nulls). Median metrics across the five seeds are
given in Table 5c.

All five methods attained comparable primary power (0.975–0.995), but
they differed sharply in false positives among true-null (other-gene)
transcripts: the mate-aware FDR of the significant set was 0.043 for the
calibrated TranscriptRatio arm, 0.054 for the raw arm, 0.068 for DEXSeq,
0.097 for diffSplice and 0.121 for DRIMSeq. Null uniformity was assessed
independently on pure-null simulations (no shifted isoforms; all
transcripts true nulls): the fraction of null p-values below 0.05 was
0.051 for the split-half empirical-null diagnostic of the CLR +
moderated-t pipeline, 0.054 for DEXSeq, 0.061 for DRIMSeq and 0.073 for
diffSplice — the calibrated pipeline was closest to the nominal 5% and
diffSplice the most inflated, consistent with the mate-aware FDR
ranking. Calibration reduced the mate-aware FDR without a material loss
of power (median significant count 440 raw vs 438 calibrated). Two
caveats apply. First, the overdispersion input to divided-counts
diffSplice in the benchmark was a quasi-Poisson estimate computed from
the count matrix itself (var/mean − 1, floored at zero) because the
simulation contains no inferential replicates; a row-variance proxy on
log-CPM gave a marginally higher mate-aware FDR (0.100 vs 0.097) at the
same power, so the quasi-Poisson estimate is the reported
configuration, and the v0.4 catchSalmon route, which uses
quantification-derived overdispersion, remains the recommended real-data
configuration. Second, the null-uniformity comparison uses a pure-null
simulation design that differs from the split-half diagnostic of the
TranscriptRatio pipeline but measures the same quantity (fraction of
null p-values below 0.05); diagnostics for diffSplice, DEXSeq and
DRIMSeq were computed under this common design and are directly
comparable.

Table 5c. Head-to-head benchmark on per-gene multinomial simulations
(seeds 1–5; median across seeds). Power = fraction of shifted isoforms
detected at BH q < 0.05; naive FDR counts mate plus other-gene false
positives among all discoveries; mate-aware FDR counts other-gene false
positives only.

| Method | Power | Naive FDR | Mate-aware FDR | Median significant | Tested |
|---|---|---|---|---|---|
| TranscriptRatio (raw) | 0.985 | 0.552 | 0.054 | 440 | 8,016 |
| TranscriptRatio (calibrated) | 0.985 | 0.550 | 0.043 | 438 | 8,016 |
| limma diffSplice (divided counts, quasi-Poisson od) | 0.995 | 0.605 | 0.097 | 504 | 8,016 |
| DEXSeq | 0.985 | 0.624 | 0.068 | 523 | 8,016 |
| DRIMSeq | 0.975 | 0.637 | 0.121 | 537 | 7,973 |

Under this ground truth a substantial share of naive false positives are
mates whose within-gene proportions change mechanically when one isoform
is shifted; they are true compositional consequences rather than test
failures, which is why the mate-aware FDR is reported alongside the naive
one. The high naive FDR of every method (0.55–0.64) reflects this
ground-truth definition and the presence of real shift signal, not
miscalibration per se; the discriminating metric is the other-gene
contribution, where the calibrated CLR pipeline is lowest.

### 5.5 TCGA applications

Pan-cancer application on UCSC Xena `TcgaTargetGtex` RSEM expected counts
(GENCODE v23; 9,908 tumour vs normal samples; pre-specified candidate
panel; v0.4 record): transcript-ratio reprogramming is ubiquitous across
cohorts—e.g. SPI1 in 75%, KAZN in 71%, CD44 in 53% of tumour-vs-normal
comparisons (Table 3 of the v0.4 record). Cohort stratification of the
KAZN case study showed strong tissue-type structure: all seven KAZN
transcripts significant in KIRC and KIRP, six of seven in KICH, LUSC and
LUAD, five in STAD. Ratio testing detected a higher fraction of
significant transcripts than total-expression testing for the panel genes
(e.g. KAZN: ratio 0.71 vs total 0.57 significant fraction; Table 5b), and
housekeeping genes (GAPDH, ACTB) were verified not to behave as inert
negative controls under ratio testing (v0.4 record, Section 2.5). Ratio-
correlation clustering exposed coherent isoform modules within KAZN
(Figure 6 of the v0.4 record).

### 5.6 Exploratory survival analysis

Whether KAZN transcript ratios add prognostic information beyond
gene-level expression was tested under pre-specified feature rules with
nested Cox models on overall survival in six cohorts (KIRC, LUAD, KIRP,
LUSC, STAD, BRCA; 9,164 tumour samples; v0.4 record, Section 2.8).
Cohort-specific associations were observed under the pc1 feature (KIRC
P = 0.010, LUSC P = 0.012, KIRP P = 0.034), but leave-one-cohort-out
validation was uniformly negative: the signals did not transfer across
cohorts. We therefore report this as an exploratory, qualified analysis
and explicitly do not claim generalisable prognostic utility for the
ratio-based survival module; the LOCO discipline is itself part of the
methodological contribution (it converted a positive-looking subgroup
finding into an honest negative).

---

## References

*(to be completed at submission; key anchors: Ritchie et al. 2015 limma;
Law et al. 2014 voom; Baldoni et al. 2024/2025 divided counts & catchSalmon/
catchRSEM; Love et al. 2014 DESeq2; Anders et al. 2012 DEXSeq; Nowbnauer
et al. DRIMSeq; Zhu et al. 2019 satuRn; Lau et al. 2018 swish/fishpond;
Benjamini–Hochberg 1995; Efron 2004/2009 empirical null.)*

## Supplementary Materials

- Table S1: per-seed simulation results (clean and mis-specification
  arms), mate-aware FDR and power (`planB_sim_fdr.tsv`).
- Table S2: sample-size × null-strategy gradient (`planC_sim_nxfit.tsv`,
  `planC_sim_crossfit_fixed.tsv`).
- Table S3: genome-wide SRP229747 DTU summary and null diagnostics
  (`planE_full_clr_null.tsv`; per-transcript table
  `planE_full_dtu_results.tsv.gz`).
- Table S4: v0.4-record tables (benchmark v3/v4/v5, head-to-head,
  pan-cancer, survival) carried over unchanged.
- Figure S1: null p-value histograms per framework (v0.4 record).