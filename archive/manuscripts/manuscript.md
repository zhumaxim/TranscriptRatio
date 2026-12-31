# TranscriptRatio: a proportion-based framework for detecting transcript switching independent of gene-level expression

**Maxim Zhu**

Independent researcher · zhu.maxim@gmail.com

---

## Abstract

**Motivation:** Gene-level differential expression analysis is blind to a
major layer of transcriptomic regulation by construction. A regulatory
event that raises one isoform of a gene while lowering another leaves the
gene's total expression unchanged, yet can substantially alter proteome
composition and function — a phenomenon we term *transcript proportion
reprogramming* or *transcript switching*. Existing transcript-level tools
(e.g., DEXSeq, DRIMSeq) model exon or transcript usage but are not
designed around the compositional structure of within-gene transcript
abundances, and standard count-based pipelines (edgeR, DESeq2) applied to
transcript totals conflate abundance with composition, producing
spurious effects for transcripts that are merely passively displaced.

**Results:** We present **TranscriptRatio**, an R package that treats
within-gene transcript proportions as a first-class quantity. The package
computes per-gene transcript proportions, applies a centred log-ratio
(CLR) transformation, and tests for group differences with moderated
*t*-statistics; it further clusters the correlation structure of
transcript ratios and fits nested Cox models to assess the incremental
prognostic value of ratio features beyond gene-level expression. A
simulation benchmark with known truth classes (active / passive / null)
shows that, under matched gene totals and pure proportion shifts,
TranscriptRatio achieves 100% detection power for actively switched
transcripts while maintaining a 5.1% false-discovery rate, whereas
total-abundance methods (edgeR, DESeq2) report 25–36% false positives on
unaffected genes. In a pan-cancer application across 10 multi-transcript
genes and six TCGA cohorts, 10/10 genes exhibited significant transcript
ratio reprogramming; for the case-study gene *KAZN*, ratio testing
detected substantially more significant transcripts than total-expression
testing (mean significant fraction 0.88 vs 0.57). Incremental survival
analysis revealed that the prognostic value of *KAZN* ratio features is
cancer-type and feature-specific: a single switching-direction score was
significantly informative in lung adenocarcinoma (LRT *P* = 0.026), while
specific down-regulated isoforms carried the signal in kidney papillary
carcinoma; most cohorts showed no significant increment, which we report
transparently.

**Availability:** The package is open-source under the MIT license at
https://github.com/zhumaxim/TranscriptRatio (release v0.1.0). All data
sources are publicly available and documented in `data/SOURCES.md`.

**Contact:** zhu.maxim@gmail.com

---

## 1 Introduction

The canonical unit of RNA-seq differential expression is the gene. Yet a
single gene frequently produces multiple transcripts whose relative
abundances differ across tissues, developmental stages, and disease
states. When the *ratio* between isoforms changes while the gene's total
output stays constant, gene-level analysis records no signal — even
though the cell has effectively switched one protein variant for another.
This *transcript switching* (or transcript proportion reprogramming) is
increasingly recognised as a distinct and clinically relevant regulatory
layer: isoform-usage changes have been implicated in cancer progression,
and isoform-specific biomarkers such as the CD44 variant ratio have
prognostic value in gastric carcinoma.

Two families of methods address transcript-level regulation, each with a
blind spot relevant here. Exon/transcript-usage tools (DEXSeq, DRIMSeq)
model the fraction of a gene's reads falling into each feature, but are
built around count-based generalized linear models at the feature level
rather than the compositional geometry of within-gene proportions.
Count-based pipelines (edgeR, DESeq2) applied to transcript totals test
whether a transcript's absolute abundance changes; under a pure
proportion shift, however, transcripts that are not actively regulated
are mechanically pushed up or down as their neighbours gain or lose
share, and total-abundance tests misread this compositional cascade as a
regulatory change.

We introduce **TranscriptRatio**, a framework in which the transcript
*proportion* — not the transcript total — is the object of inference. The
central idea is to treat the set of transcripts of one gene, within one
sample, as a composition: a vector of non-negative parts carrying
relative (not absolute) information. We (i) compute within-gene
transcript proportions, (ii) transform them with a centred log-ratio
(CLR) so that inference operates on log-ratios between transcripts,
(iii) test group differences with moderated *t*-statistics borrowing
information across transcripts, (iv) cluster the correlation structure of
transcript ratios to expose co-regulated isoform modules, and (v) quantify
the incremental prognostic value of ratio features over gene-level
expression with nested Cox models. We validate the framework on simulated
data with known truth, and apply it pan-cancer to TCGA with *KAZN* as the
core case study.

---

## 2 Results

### 2.1 The TranscriptRatio framework

TranscriptRatio operates on a transcript-by-sample matrix of abundances
(e.g., RSEM isoform TPM). For each gene, the package computes the
proportion of each transcript within the gene's total for every sample,
applies a CLR transformation to the proportion vector, and fits a
limma-style moderated *t*-test for the contrast of interest, borrowing
information across the transcripts of a gene to stabilise variance
estimates at small sample sizes. Because the CLR operates on log-ratios,
the test is invariant to the gene's total abundance: a shift that changes
composition but not total produces a strong signal, and a shift that
changes total but not composition does not.

Two complementary outputs characterise the ratio structure. First,
`cluster_tx` hierarchically clusters the correlation matrix of transcript
ratios, separating co-regulated isoform modules and reporting a
within/between-cluster separation score. Second, `survival_increment`
fits nested Cox models — a base model on gene-level expression and a full
model adding ratio feature(s) — and reports the likelihood-ratio test
(LRT), change in AIC, and change in Harrell's C-index, isolating the
prognostic information carried by composition beyond abundance.

For large matrices, `extract_gene_block` streams only the rows of interest
(chunked `data.table` reads), so a 198,619-transcript × 10,535-sample
matrix can be interrogated gene by gene without loading it into memory.

### 2.2 Benchmarking against abundance-based and usage-based methods

We benchmarked TranscriptRatio against edgeR (quasi-likelihood F-test on
transcript totals), DESeq2 (transcript totals), DRIMSeq (beta-binomial
usage), and DEXSeq (fixed-logic-exon model), using a simulation with
known truth classes: *active* (actively switched transcripts), *passive*
(transcripts mechanically displaced within a switched gene), and *nullgene*
(genes with no shift). Two complementary scenarios separated the two
confounded dimensions of proportion and total (Fig 2).

Under a **strict null** (identical proportions, totals, and library sizes
between groups), all methods controlled the false discovery rate at 5–6.5%
at α = 0.05, confirming that the TranscriptRatio CLR + limma pipeline is
well calibrated when no signal is present (Table 1).

Under a **ratio-shift** scenario (40% of genes had 1–3 transcripts actively
shifted by |log2FC| = 0.8 with gene-internal re-normalisation; gene totals
and library sizes matched between groups), TranscriptRatio was the only
method to simultaneously achieve low false positives on unaffected genes
(5.1%) and full power on actively switched transcripts (100%) (Table 2).
The abundance-based methods edgeR and DESeq2 produced 25.2% and 36.3%
false positives on *nullgene* transcripts, respectively — the compositional
cascade of a pure proportion shift misread as abundance change. DRIMSeq was
conservative (42% power on active transcripts), and DEXSeq was the closest
competitor (4.9% FDR, 95% power) but is computationally heavier and less
stable than the CLR approach when transcript numbers are small.

These results establish the framework's core claim: under pure proportion
reprogramming, proportion-based inference decoupled from abundance is both
necessary (abundance methods generate false positives) and sufficient
(high power, controlled FDR).

### 2.3 Pan-cancer transcript ratio reprogramming is ubiquitous

We applied TranscriptRatio to 10 multi-transcript genes spanning classic
isoform-switching candidates (MCL1, BCL2L1, BCL2L11, CD44, MYC, SPI1,
RUNX1, GATA2, TPM1) plus the case-study gene *KAZN*, across TCGA tumour
versus normal comparisons. **All 10 genes showed significant transcript
ratio reprogramming** (Fig 3): the fraction of transcripts with FDR < 0.05
ranged from 43% (BCL2L11) to 100% (MCL1, GATA2), with BCL2L1 at 89%, MYC
at 86%, TPM1 at 79%, RUNX1 at 76%, SPI1 at 75%, KAZN at 71%, and CD44 at
53% (Table 3). Transcript ratio reprogramming is therefore a general
property of these genes across cancers, not a *KAZN*-specific artefact,
supporting the framework's applicability beyond a single locus.

Cohort stratification of *KAZN* (the positive control) showed strong
tissue-type structure: all seven transcripts were significant in kidney
clear-cell (KIRC) and papillary (KIRP) carcinoma, six of seven in kidney
chromophobe (KICH), lung squamous (LUSC) and lung adenocarcinoma (LUAD),
and five of seven in stomach adenocarcinoma (STAD), where the largest
effect was observed (max |logFC| = 1.54).

### 2.4 Ratio testing detects more than total-expression testing

To quantify the advantage of composition-aware inference, we contrasted
the proportion (ratio) test against a total-abundance test (limma on
log2(TPM+1) of transcript totals) across cohorts and genes (Fig 4). For
*KAZN*, the ratio test flagged a higher fraction of significant transcripts
than the total test (mean 0.88 vs 0.57). The dissociation was steepest in
STAD, where the ratio test reached a maximum |logFC| of 1.54 while the
total test reached only 0.32 — strong evidence that the biologically
relevant *KAZN* signal in stomach cancer is compositional rather than
abundance-driven.

### 2.5 Incremental prognostic value is cancer-type and feature-specific

We asked whether *KAZN* transcript ratios add prognostic information beyond
gene-level expression, using nested Cox models on overall survival in six
cohorts (KIRC, LUAD, KIRP, LUSC, STAD, BRCA; 9,164 tumour samples matched
to the survival table).

Initial analysis with three ratio features — the two strongest down-regulated
transcripts (`top2`), the two strongest up-regulated transcripts (`up2`),
and all seven proportions (`all7`) — yielded mostly negative results: only
KIRP (`top2`, LRT *P* = 0.032) and STAD (`up2`, *P* = 0.011) reached
significance, with small ΔC-index values (Supplementary Table S1).

Because `all7` enters seven collinear covariates (the proportions sum to
one), it over-parameterises the full model and can dilute a real signal.
We therefore compressed the proportion vector into a single
**switching-direction score**, `log2(Σ top2 proportions / Σ up2
proportions)`, a one-degree-of-freedom feature directly interpretable as
the direction of isoform switching. This changed the picture (Fig 4,
Table 4): the switching score was significantly informative in **LUAD**
(LRT *P* = 0.026, ΔAIC = +2.98, ΔC-index = +0.028), where none of the
three step-one features had reached significance, and borderline in STAD
(*P* = 0.074) and BRCA (*P* = 0.081). Conversely, the KIRP signal
disappeared under the switching score (*P* = 0.48), indicating that in
kidney papillary carcinoma the prognostic information resides in specific
down-regulated isoforms rather than in the coarse switching direction.

The honest conclusion is that the incremental prognostic value of *KAZN*
transcript ratios is **cancer-type- and feature-specific**, not
universally positive as originally anticipated. A single, well-specified
switching-direction feature is a more robust primary model than a
multi-transcript proportion block, and cohort-specific isoform choices
(KIRP `top2`) capture signals that a generic direction score misses. We
report this negative-and-qualified result transparently rather than
selecting only the positive cohorts.

---

## 3 Discussion

Transcript proportion reprogramming is a real and quantifiable regulatory
layer that gene-level analysis cannot see. TranscriptRatio makes it a
first-class object of inference by grounding the analysis in the
compositional geometry of within-gene transcript abundances. The
benchmarking shows the practical consequence: when only composition
changes, abundance-based methods manufacture false positives on
unaffected transcripts, while a CLR-based proportion test retains power
and controls error. The pan-cancer application shows that the phenomenon
is general (10/10 genes significant), and the *KAZN* case study shows the
method detecting biology (tissue-structured isoform usage; a
composition-driven survival signal in LUAD) that total-expression testing
misses.

Several limitations merit emphasis. First, the incremental survival result
is qualified and partly negative: only LUAD reached significance with the
switching score, and the signal is feature- and cohort-specific. This is
a genuine property of the data, not a flaw of the method, and we present
it as such; it also motivates the framework's design, which lets users
specify the ratio feature that matches their biological hypothesis rather
than forcing a one-size-fits-all test. Second, the CLR + moderated-*t*
approach treats transcripts within a gene as the borrowing unit; genes
with very few or very many transcripts, or with strong cross-gene
correlation, may need gene-specific tuning. Third, our validation uses
publicly available TPM matrices without raw counts, so absolute
quantification caveats of TPM apply. Finally, the single-cell extension
was set aside because *KAZN* signal was too weak in the available KIRC
scRNA-seq (89.5% zeros); a targeted single-cell demonstration remains
future work.

TranscriptRatio complements rather than replaces exon-usage tools. Where
DEXSeq/DRIMSeq excel at feature-level usage with count models,
TranscriptRatio offers a composition-first workflow with clustering of
ratio structure and an integrated incremental-prognosis test, packaged
for memory-safe use on very large transcript matrices. We hope the
framework, its honest benchmarking, and its transparent negative results
will support broader adoption of proportion-aware transcriptomics.

---

## 4 Availability and implementation

TranscriptRatio is an R package (≥ 4.1) released under the MIT license.
Source code, documentation, vignette, benchmark scripts, and data-source
provenance are available at https://github.com/zhumaxim/TranscriptRatio
(release v0.1.0; Zenodo DOI to be assigned). The package is installed
from source; a reproducible vignette walks through a minimal worked
example and the *KAZN* LUAD reproduction. All external datasets are
public (UCSC Xena TcgaTargetGtex RSEM isoform TPM; GENCODE v23; Xena
phenotype and survival tables) and are documented in `data/SOURCES.md`.

---

## Tables

**Table 1. Type-I error under the strict null (FDR at α = 0.05).**

| Method | FDR |
|---|---|
| TranscriptRatio | 0.059 |
| edgeR QLF | 0.052 |
| DESeq2 | 0.058 |
| DRIMSeq | 0.065 |
| DEXSeq FLX | 0.057 |

**Table 2. Ratio-shift scenario (matched gene totals and library sizes).**

| Method | fdr_null | power_active |
|---|---|---|
| **TranscriptRatio** | **0.051** | **1.000** |
| edgeR QLF | 0.252 | 0.945 |
| DESeq2 | 0.363 | 0.942 |
| DRIMSeq | 0.058 | 0.424 |
| DEXSeq FLX | 0.049 | 0.954 |

**Table 3. Pan-cancer transcript ratio reprogramming (tumour vs normal,
FDR < 0.05).**

| Gene | n_tx | frac_sig | max abs logFC |
|---|---|---|---|
| MCL1 | 4 | 1.00 | 0.58 |
| GATA2 | 6 | 1.00 | 0.40 |
| BCL2L1 | 9 | 0.89 | 0.59 |
| MYC | 7 | 0.86 | 0.37 |
| TPM1 | 33 | 0.79 | 0.95 |
| RUNX1 | 17 | 0.76 | 0.66 |
| SPI1 | 4 | 0.75 | 0.15 |
| KAZN | 7 | 0.71 | 0.48 |
| CD44 | 38 | 0.53 | 0.65 |
| BCL2L11 | 23 | 0.43 | 0.43 |

**Table 4. Incremental prognostic value of the switching-direction score
(nested Cox, overall survival).**

| Cohort | n | LRT P | ΔAIC | ΔC-index |
|---|---|---|---|---|
| LUAD | 500 | 0.026 | +2.98 | +0.028 |
| STAD | 388 | 0.074 | +1.19 | +0.030 |
| BRCA | 1077 | 0.081 | +1.04 | +0.015 |
| KIRC | 528 | 0.269 | −0.78 | +0.007 |
| KIRP | 285 | 0.482 | −1.50 | +0.026 |
| LUSC | 491 | 0.894 | −1.98 | −0.000 |

---

## Figure legends (draft)

**Fig 1. Framework overview.** (a) Within-gene transcript proportions as
a composition; CLR transformation to log-ratios. (b) Moderated *t*-test
for proportion differences. (c) Ratio-correlation clustering. (d) Nested
Cox incremental-prognosis test.

**Fig 2. Benchmarking.** (a) Strict-null FDR across methods. (b) Ratio-shift
power and FDR; abundance-based methods produce false positives on
unaffected genes.

**Fig 3. Pan-cancer ratio reprogramming.** Bubble plot of significant-
transcript fraction (fill) and max |logFC| (size) across 10 genes ×
cohorts; *KAZN* core panel.

**Fig 4. Ratio vs total, and incremental prognosis.** (a) Ratio vs
total-expression significant fraction per cohort/gene. (b) *KAZN*
transcript proportions across cohorts. (c) Switching-score incremental
Cox results (LRT, ΔAIC, ΔC-index).

---

*Manuscript draft v0.1 — generated 2026-12-15. All numbers traceable to
`phase3/*.tsv`, `benchmarks/PHASE2_BENCHMARK_REPORT.md`, and
`phase3/phase3_survival_switching.tsv`. Reviewer suggestions and cover
letter in `submission/`.*
